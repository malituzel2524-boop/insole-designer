"""cadwalk_extract.py - make the pressure maps in cadwalk.json / cadwalk_mean.csv from the raw CAD WALK dataset.

Dataset: Booth, B.G. et al. (2018) "A large-scale plantar pressure dataset from healthy adults walking
barefoot" - CAD WALK Healthy Controls, Zenodo record 1265420 (CC BY-NC-SA). Unzip it to data/HealthyControls.
Each trial is a NIfTI file (34 x 19 x T, 7.62 x 5.08 mm, 2 ms, N/cm2). Here, per trial: peak pressure over
time -> orient heel-to-toe (centre of pressure moves from heel to toe) -> mirror left feet -> crop ->
resample so the foot length is 60 rows of 4 mm (physical aspect kept) on a 63 x 27 grid. Per person the
median of the 48 trials; the mean over the 55 people is cadwalk_mean.csv.
    pip install nibabel numpy scipy openpyxl
    python cadwalk_extract.py
"""
import nibabel as nib, numpy as np, openpyxl, os, json, glob
from scipy.ndimage import zoom, center_of_mass
R='data/HealthyControls'; DX,DY=7.62,5.08   # along foot, across foot (mm)
wb=openpyxl.load_workbook(f'{R}/metadata.xlsx'); ws=wb.active
meta={r[0]:dict(height=r[2],mass=r[3],age=r[4],sex=r[5],shoe=r[6]) for r in ws.iter_rows(values_only=True) if r[0] and str(r[0]).startswith('C')}
NY,NX,CELL=63,27,4.0; LEN_ROWS=60   # standard grid: foot length -> 60 rows (240 mm), centred
def peak_map(path):
    d=np.asarray(nib.load(path).dataobj,dtype=np.float32)*10.0   # N/cm2 -> kPa
    F=d.sum(axis=(0,1)); on=np.where(F>0)[0]
    if len(on)<20: return None
    d=d[:,:,on[0]:on[-1]+1]
    P=d.max(axis=2)
    # heel->toe orientation: COP along axis 0 moves from heel (early) to toe (late)
    t=np.arange(d.shape[2]); w=d.sum(axis=1)   # (34,T)
    cop=(w*np.arange(d.shape[0])[:,None]).sum(0)/np.maximum(w.sum(0),1e-9)
    early=cop[:len(t)//5].mean(); late=cop[-len(t)//5:].mean()
    if early>late: P=P[::-1,:]          # make row 0 = heel
    return P
def standardise(P,left):
    if left: P=P[:,::-1]                 # mirror left feet -> right
    m=P>0.03*P.max(); rows=np.where(m.any(1))[0]; cols=np.where(m.any(0))[0]
    P=P[rows[0]:rows[-1]+1, cols[0]:cols[-1]+1]
    L=P.shape[0]*DX; Wd=P.shape[1]*DY
    sy=LEN_ROWS/P.shape[0]; sx=(Wd/L*LEN_ROWS*CELL/CELL)/P.shape[1]*(DY/DX)*(DX/DY)  # keep physical aspect: width_cells = Wd/CELL * (LEN_ROWS*CELL/L)
    wcells=Wd/CELL*(LEN_ROWS*CELL/L)
    Q=zoom(P,(sy,wcells/P.shape[1]),order=1); Q[Q<0]=0
    G=np.zeros((NY,NX),np.float32); r0=1; c0=max(0,(NX-Q.shape[1])//2)
    h=min(Q.shape[0],NY-r0); w=min(Q.shape[1],NX-c0); G[r0:r0+h,c0:c0+w]=Q[:h,:w]
    return G,L,Wd
subjects={}; allmaps=[]; info={}
for sid in sorted(meta):
    maps=[];Ls=[];Ws=[]
    for f in sorted(glob.glob(f'{R}/{sid}/*_foot_trial_*.nii')):
        P=peak_map(f)
        if P is None: continue
        G,L,Wd=standardise(P,'left' in os.path.basename(f)); maps.append(G); Ls.append(L); Ws.append(Wd)
    M=np.median(np.stack(maps),axis=0)
    subjects[sid]=M; allmaps.append(M)
    info[sid]=dict(meta[sid],n_trials=len(maps),foot_len_mm=round(float(np.median(Ls))),foot_w_mm=round(float(np.median(Ws))),peak_kPa=round(float(M.max())))
    print(sid,info[sid])
mean=np.mean(np.stack(allmaps),axis=0)
os.makedirs('out/subjects',exist_ok=True)
np.savetxt('out/cadwalk_mean.csv',np.round(mean,1),delimiter=',',fmt='%.1f')
for sid,M in subjects.items(): np.savetxt(f'out/subjects/{sid}.csv',np.round(M,1),delimiter=',',fmt='%.1f')
json.dump(info,open('out/subjects.json','w'),indent=1)
np.savez_compressed('out/all.npz',mean=mean,**subjects)
print('mean peak',mean.max(),'median subject peak',np.median([v['peak_kPa'] for v in info.values()]))
