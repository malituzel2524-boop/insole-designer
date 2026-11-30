"""pressure_to_lattice.py  -  automatic lattice insole from a plantar pressure map.
Both the CELL SIZE and the WALL THICKNESS of a gyroid lattice follow the measured pressure.

usage:
  python pressure_to_lattice.py pressure.csv --cell-mm 4 --out heel_comfort
  python pressure_to_lattice.py pressure.png --cell-mm 5 --mode support --material TPU95A
  python pressure_to_lattice.py MUN104L.csv --cell-mm 4 --foot-len 235 --mass 62 --activity walking

input  : CSV matrix (kPa, rows along the foot), or an image (grayscale -> kPa, white = max), or .npz with key 'P'
output : <out>.stl (insole), <out>_maps.png (pressure / cell size / wall / density), <out>_report.json

rule (physics):  E* = Es (rho*)^2            Gibson-Ashby, bending-dominated sheet lattice
                 rho* ~ K t / L              sheet gyroid: K ~ 3.1 (sheet area per cell ~ 3.1 L^2)
  comfort : soft under the peaks  -> rho* falls with pressure   (load spreads; offloading, diabetic / sore feet)
  support : stiff under the peaks -> rho* rises with pressure  (stable platform; sport)
  cell size follows the density: dense regions get small cells, soft regions large cells (both levers push the same way)
  limits  : rho_min from 'no bottoming-out' at the peak pressure (strain <= EPS_MAX); wall >= printable minimum
"""
import argparse, json, os, sys
import numpy as np
from scipy.ndimage import gaussian_filter, distance_transform_edt, map_coordinates, binary_dilation, zoom
from skimage import measure
from skimage.morphology import convex_hull_image
import trimesh

E_S = {'TPU85A': 12.0, 'TPU95A': 25.0, 'TPU90A': 18.0}
K_GYR, EPS_MAX = 3.1, 0.35
K_ACT = {'standing': 0.45, 'walking': 1.0, 'running': 1.6}

# ---------------------------------------------------------------- input
def load_pressure(path, pmax_img=400.0):
    ext = os.path.splitext(path)[1].lower()
    if ext == '.csv': P = np.loadtxt(path, delimiter=',')
    elif ext == '.npz': P = np.load(path)['P']
    elif ext in ('.png', '.jpg', '.jpeg', '.tif', '.tiff'):
        from PIL import Image
        im = np.asarray(Image.open(path).convert('L'), float); P = im / 255.0 * pmax_img
    else: raise SystemExit('unknown input type ' + ext)
    P = np.nan_to_num(P.astype(float)); P[P < 0] = 0
    return P

# ---------------------------------------------------------------- design maps (on the pressure grid)
def design_maps(P, mode, material, L_range, t_min, t_max, T_ins, iteration=3):
    Es = E_S[material]; L_max, L_min = L_range
    foot = convex_hull_image(binary_dilation(P > 0.03 * P.max(), iterations=1))
    Pf = gaussian_filter(P, 1.0); Pf[~foot] = 0; p_max = float(Pf.max()); phat = np.clip(Pf / p_max, 0, 1)
    # density bounds
    E_min = (p_max / 1000.0) / EPS_MAX                       # MPa needed at the peak so strain <= EPS_MAX
    rho_min = float(np.sqrt(E_min / Es)); rho_max = min(float(K_GYR * t_max / L_min), 0.50)   # keep the lattice open (<= 50 % solid)
    rho_min = max(rho_min, K_GYR * t_min / L_max)
    if rho_min >= rho_max: raise SystemExit(f'peak {p_max:.0f} kPa needs rho {rho_min:.2f} >= printable max {rho_max:.2f}: use a stiffer material or thicker walls')
    rho = rho_max - (rho_max - rho_min) * phat if mode == 'comfort' else rho_min + (rho_max - rho_min) * phat
    rho[~foot] = rho_max
    # cell size follows the density: dense -> small cells, sparse -> large cells (both levers push the same way -> wider stiffness range)
    rn = (rho - rho_min) / (rho_max - rho_min)
    L_mid = 0.5 * (L_max + L_min); t_mid = 0.5 * (t_min + t_max)
    if iteration == 1:      # v1: ONE cell size everywhere, only the wall thickness follows the pressure
        L = np.full_like(rho, L_mid); t = np.clip(rho * L / K_GYR, t_min, t_max)
    elif iteration == 2:    # v2: ONE wall thickness, only the cell size follows the pressure (dense = small cells)
        t = np.full_like(rho, min(t_min + 0.2, t_mid)); L = np.clip(K_GYR * t / np.maximum(rho, 1e-6), L_min, L_max)
    else:                   # v3: both levers follow the pressure
        L = L_max - (L_max - L_min) * rn; t = np.clip(rho * L / K_GYR, t_min, t_max)              # wall thickness that gives rho at that cell size
    rho_eff = K_GYR * t / L                                   # what the clamped wall actually gives
    E = Es * rho_eff ** 2; defl = (Pf / 1000.0) / E * T_ins
    rep = dict(iteration=iteration, mode=mode, material=material, p_max_kPa=round(p_max), p_mean_kPa=round(float(Pf[foot].mean())),
               cell_mm=[round(float(L[foot].min()), 1), round(float(L[foot].max()), 1)], wall_mm=[round(float(t[foot].min()), 2), round(float(t[foot].max()), 2)],
               rho=[round(float(rho_eff[foot].min()), 3), round(float(rho_eff[foot].max()), 3)], E_MPa=[round(float(E[foot].min()), 2), round(float(E[foot].max()), 2)],
               deflection_peak_mm=round(float(defl[foot].max()), 1), deflection_median_mm=round(float(np.median(defl[foot])), 2))
    return dict(P=P, Pf=Pf, foot=foot, L=L, t=t, rho=rho_eff, E=E, defl=defl, rep=rep)

# ---------------------------------------------------------------- geometry
def build(D, cell_mm, T_ins, vox, levels, out_stl, skin=1.0, edge_smooth_mm=3.0):
    L, t, foot = D['L'], D['t'], D['foot']; ny, nx = L.shape
    xs = np.arange(-0.73 * vox, nx * cell_mm, vox); ys = np.arange(-0.73 * vox, ny * cell_mm, vox); zs = np.arange(-0.73 * vox, T_ins + 1.3 * vox, vox)
    GX, GY, GZ = np.meshgrid(xs, ys, zs, indexing='ij')
    ci = GX[:, :, 0] / cell_mm - 0.5; cj = GY[:, :, 0] / cell_mm - 0.5
    samp = lambda A, order=1, mode='nearest': map_coordinates(A.T, [ci.ravel(), cj.ravel()], order=order, mode=mode).reshape(ci.shape)
    L_xy = samp(gaussian_filter(L, 1.0)); t_xy = samp(gaussian_filter(t, 1.0)); r_xy = samp(gaussian_filter(D['rho'], 1.0))
    # smooth outline: blur the footprint at voxel resolution, threshold -> rounded edge
    f_xy = samp(foot.astype(float), order=1, mode='constant'); f_xy = gaussian_filter(f_xy, edge_smooth_mm / vox) > 0.5
    # cell-size ZONES: each column takes the nearest level; zones meet through a 2 mm blend band and a thin solid rib
    levels = np.array(sorted(levels, reverse=True), float)
    if np.ptp(L_xy) < 0.5: levels = np.array([float(np.median(L_xy))])   # one cell size everywhere (iteration 1)
    idx = np.argmin(np.abs(L_xy[:, :, None] - levels[None, None, :]), axis=2)
    fields = []
    for Li in levels:
        k = 2 * np.pi / Li
        g = np.sin(k * GX) * np.cos(k * GY) + np.sin(k * GY) * np.cos(k * GZ) + np.sin(k * GZ) * np.cos(k * GX)
        fields.append(np.abs(g) - (0.025 + 1.48 * r_xy)[:, :, None])   # |g| <= c <-> volume fraction rho (calibrated: rho 0.25 -> c 0.395, 0.5 -> 0.765)
    F = np.zeros_like(GX); Wsum = np.zeros(GX.shape[:2]); rib = np.full(GX.shape[:2], 1e9)
    for i in range(len(levels)):
        z = idx == i
        if not z.any(): continue
        sd = (distance_transform_edt(z) - distance_transform_edt(~z)) * vox          # + inside this zone
        w = np.clip(sd / 2.0 + 0.5, 0, 1)                                              # 2 mm blend band
        F += w[:, :, None] * fields[i]; Wsum += w; rib = np.minimum(rib, np.abs(sd))
    F /= np.maximum(Wsum, 1e-6)[:, :, None]
    if len(np.unique(idx)) > 1: F = np.minimum(F, ((rib - 0.5) / 3.0)[:, :, None])   # 1 mm rib on zone boundaries
    F = np.minimum(F, GZ - skin)                                                     # bottom skin
    d_out = distance_transform_edt(~f_xy) * vox; d_in = distance_transform_edt(f_xy) * vox
    F = np.maximum(F, ((d_out - d_in) / 3.0)[:, :, None])                            # footprint
    F = np.maximum(F, np.maximum(-GZ, GZ - T_ins))                                    # top / bottom planes
    v, f, _, _ = measure.marching_cubes(np.pad(F.astype(np.float32), 1, constant_values=1.0), 0.0, spacing=(vox,) * 3)
    v += [xs[0] - vox, ys[0] - vox, zs[0] - vox]
    m = trimesh.Trimesh(v, f); m.update_faces(m.nondegenerate_faces()); m.merge_vertices()
    m = sorted(m.split(only_watertight=False), key=lambda x: -abs(x.volume))[0]; m.fix_normals(); m.export(out_stl)
    return m

def maps_figure(D, cell_mm, out_png, title):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    foot = D['foot']; plt.rcParams.update({'font.size': 13})
    fig, axs = plt.subplots(1, 4, figsize=(13, 5.2))
    for ax, A, tt, cm, lab in zip(axs, (D['Pf'], D['L'], D['t'], D['rho']), ('measured pressure', 'cell size', 'wall thickness', 'relative density'), ('inferno', 'magma_r', 'cividis', 'viridis_r'), ('kPa', 'mm', 'mm', 'ρ*')):
        im = ax.imshow(np.where(foot, A, np.nan), origin='lower', cmap=cm, extent=[0, A.shape[1] * cell_mm, 0, A.shape[0] * cell_mm]); ax.set_title(tt); ax.set_xticks([]); ax.set_yticks([])
        cb = plt.colorbar(im, ax=ax, fraction=0.08, pad=0.03); cb.set_label(lab)
    fig.suptitle(title); plt.tight_layout(); plt.savefig(out_png, dpi=170, bbox_inches='tight'); plt.close(fig)

# ---------------------------------------------------------------- main
if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('pressure'); ap.add_argument('--cell-mm', type=float, required=True, help='size of one pressure cell in mm')
    ap.add_argument('--out', default=None); ap.add_argument('--mode', default='comfort', choices=['comfort', 'support']); ap.add_argument('--material', default='TPU85A', choices=E_S)
    ap.add_argument('--foot-len', type=float, help='rescale the map to this foot length (mm)'); ap.add_argument('--mass', type=float, help='scale pressure with body mass (reference 70 kg)')
    ap.add_argument('--activity', default=None, choices=K_ACT, help='scale pressure: standing 0.45, walking 1, running 1.6')
    ap.add_argument('--cells', default='12,9,6', help='cell sizes mm, largest..smallest (low..high pressure)'); ap.add_argument('--wall', default='0.8,1.8', help='printable wall range mm')
    ap.add_argument('--thickness', type=float, default=10.0); ap.add_argument('--vox', type=float, default=0.6); ap.add_argument('--pmax-img', type=float, default=400.0, help='kPa of a white pixel for image input')
    ap.add_argument('--edge-smooth', type=float, default=3.0)
    ap.add_argument('--iteration', type=int, default=3, choices=[1, 2, 3], help='1: wall only, 2: cell size only, 3: both')
    a = ap.parse_args()
    P = load_pressure(a.pressure, a.pmax_img); cell = a.cell_mm
    if a.foot_len:
        s = a.foot_len / (P.shape[0] * cell); P = zoom(P, s, order=1); P[P < 0] = 0   # keep cell size, resample the map
    if a.mass: P = P * a.mass / 70.0
    if a.activity: P = P * K_ACT[a.activity]
    levels = [float(x) for x in a.cells.split(',')]; t_min, t_max = [float(x) for x in a.wall.split(',')]
    D = design_maps(P, a.mode, a.material, (max(levels), min(levels)), t_min, t_max, a.thickness, a.iteration)
    out = a.out or os.path.splitext(os.path.basename(a.pressure))[0] + f'_{a.mode}_it{a.iteration}'
    m = build(D, cell, a.thickness, a.vox, levels, out + '.stl')
    D['rep'].update(stl=out + '.stl', faces=int(len(m.faces)), watertight=bool(m.is_watertight), volume_cm3=round(float(m.volume) / 1000, 1), mass_g_TPU=round(float(m.volume) / 1000 * 1.2))
    json.dump(D['rep'], open(out + '_report.json', 'w'), indent=1)
    np.savez_compressed(out + '_design.npz', P=D['Pf'], foot=D['foot'], L=D['L'], t=D['t'], rho=D['rho'], cell_mm=cell)
    maps_figure(D, cell, out + '_maps.png', f'{out}: iteration {a.iteration} — ' + {1:'wall thickness follows the pressure (one cell size)',2:'cell size follows the pressure (one wall)',3:'cell size AND wall follow the pressure'}[a.iteration] + f' ({a.mode})')
    print(json.dumps(D['rep'], indent=1))
