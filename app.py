"""Insole designer - web app.   run:  streamlit run app.py
Inputs: body mass, foot length, activity, goal (comfort/support), iteration (1/2/3) - or upload your own pressure map (CSV / image).
Output: design maps + STL download."""
import io, json, os, sys, tempfile
import numpy as np, streamlit as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pressure_to_lattice as ptl
from scipy.ndimage import zoom

st.set_page_config(page_title='Pressure → Lattice insole', layout='wide')
st.title('Pressure map → lattice insole')
st.caption('MANU 453 · A3 · The Middle — the insole follows the pressure data. Same script as the printed parts.')

with st.sidebar:
    st.header('1 · Pressure data')
    src = st.radio('Source', ['Template (104 people) scaled to me', 'Example foot (synthetic)', 'Upload my pressure map'])
    preset = None
    if src.startswith('Example'):
        preset = st.selectbox('Example', ['normal', 'flat_foot', 'high_arch', 'heel_pain', 'forefoot_hotspot', 'big_toe_overload'])
    up = None; cell = 4.0
    if src.startswith('Upload'):
        up = st.file_uploader('CSV matrix (kPa) or image (white = max)', type=['csv', 'png', 'jpg', 'jpeg'])
        cell = st.number_input('Size of one cell (mm)', 1.0, 20.0, 5.0, 0.5)
        pmax_img = st.number_input('kPa of a white pixel (images only)', 50.0, 1500.0, 400.0, 10.0)
    st.header('2 · The person')
    mass = st.slider('Body mass (kg)', 40, 130, 70)
    foot = st.slider('Foot length (mm)', 200, 310, 255)
    activity = st.selectbox('Activity', ['standing', 'walking', 'running'], index=1)
    st.header('3 · The design')
    mode = st.radio('Goal', ['comfort', 'support'], horizontal=True, help='comfort: soft under the peaks (load spreads) · support: stiff under the peaks')
    iteration = st.radio('Iteration', [1, 2, 3], index=2, horizontal=True, help='1: wall follows pressure · 2: cell size follows pressure · 3: both')
    material = st.selectbox('Material', list(ptl.E_S), index=0)
    vox = st.select_slider('Resolution (mm)', [1.0, 0.8, 0.6], value=0.8)
    go = st.button('Design the insole', type='primary')

if go:
    with st.spinner('designing…'):
        if up is not None:
            suf = os.path.splitext(up.name)[1]; tmp = tempfile.NamedTemporaryFile(suffix=suf, delete=False); tmp.write(up.read()); tmp.close()
            P = ptl.load_pressure(tmp.name, pmax_img)
        elif preset:
            P = np.loadtxt(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'feet', preset + '.csv'), delimiter=',')
            s = foot / (P.shape[0] * cell); P = zoom(P, s, order=1); P[P < 0] = 0; P = P * mass / 70.0 * ptl.K_ACT[activity]
        else:
            P = np.loadtxt(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'MUN104L.csv'), delimiter=',')
            s = foot / (P.shape[0] * cell); P = zoom(P, s, order=1); P[P < 0] = 0
            P = P * mass / 70.0 * ptl.K_ACT[activity]
        levels = [12.0, 9.0, 6.0]; t_min, t_max = 0.8, 1.8
        D = ptl.design_maps(P, mode, material, (12.0, 6.0), t_min, t_max, 10.0, iteration)
        out = tempfile.mkdtemp(); stl = os.path.join(out, f'insole_{mode}_it{iteration}.stl')
        m = ptl.build(D, cell, 10.0, vox, levels, stl)
        png = os.path.join(out, 'maps.png'); ptl.maps_figure(D, cell, png, f'iteration {iteration} · {mode} · {mass} kg · {activity}')
    c1, c2 = st.columns([3, 1])
    with c1: st.image(png, use_container_width=True)
    with c2:
        r = D['rep']; st.metric('peak pressure', f"{r['p_max_kPa']} kPa"); st.metric('cell size', f"{r['cell_mm'][0]}–{r['cell_mm'][1]} mm"); st.metric('wall', f"{r['wall_mm'][0]}–{r['wall_mm'][1]} mm")
        st.metric('sinks at the peak', f"{r['deflection_peak_mm']} mm"); st.metric('TPU', f"≈ {round(m.volume/1000*1.2)} g")
        st.download_button('⬇ download STL', open(stl, 'rb').read(), file_name=os.path.basename(stl), mime='model/stl')
        st.download_button('⬇ design report (json)', json.dumps(r, indent=1), file_name='report.json')
    st.caption('Rule: E* = Es·(ρ*)² (Gibson–Ashby). Limits: no bottoming-out at the peak pressure; printable wall ≥ 0.8 mm. '
               'Iteration 1 changes only the wall thickness, 2 only the cell size, 3 both.')
else:
    st.info('Set the person on the left (or upload a pressure map) and press **Design the insole**.')
