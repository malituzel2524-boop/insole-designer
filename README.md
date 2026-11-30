# Insole Designer — pressure map → graded lattice insole

MANU 453 · Assignment 3 "Printing data" · Team **The Middle**

**Live web tool (no install):** https://malituzel2524-boop.github.io/insole-designer/
Pick a foot pattern, set body mass / foot length / activity, choose the iteration → the 3D lattice redraws in the browser, download the STL.

## What is in this repo

| file | what it is |
|---|---|
| `index.html` | the web tool (everything runs in the browser: pressure map → design maps → gyroid lattice → STL) |
| `pressure_to_lattice.py` | the same method as a Python script, higher resolution, for the printed parts |
| `app.py` | Streamlit version of the tool (`streamlit run app.py`) |
| `MUN104L.csv` | pressure template of 104 people (Pataky et al. 2011), 63 × 27 cells, 4 mm, kPa |
| `feet/*.csv` | example feet made from the template by re-weighting regions (normal, flat foot, high arch, heel pain, forefoot hotspot, big-toe overload) |

## How the design works

1. **Pressure in.** A pressure map of the foot (kPa). Body mass, foot length and activity scale it (standing 0.45 ×, walking 1 ×, running 1.6 ×).
2. **Pressure → lattice density.** Gibson–Ashby: `E* = Es · (ρ*)²`. Comfort mode: soft (low density) under the peaks so the load spreads; support mode: stiff under the peaks.
   Limits: the lattice must not bottom out under the peak (strain ≤ 35 %), walls ≥ 0.8 mm (two nozzle lines), lattice ≤ 50 % solid.
3. **Density → geometry.** Gyroid sheet lattice, `ρ* ≈ 3.1 · t / L` (t = wall, L = cell size). Three iterations:
   - **Iteration 1** – one cell size everywhere, only the wall thickness follows the pressure
   - **Iteration 2** – one wall thickness, only the cell size follows the pressure (12 / 9 / 6 mm zones)
   - **Iteration 3** – both follow the pressure → smoothest lattice, least material
4. **Geometry → STL.** Signed-distance field on a voxel grid → surface mesh → binary STL. 1 mm bottom skin, 10 mm thick.

## Command line

    pip install numpy scipy scikit-image trimesh matplotlib pillow
    python pressure_to_lattice.py MUN104L.csv --cell-mm 4 --foot-len 255 --mass 70 --activity walking --mode comfort --iteration 3 --out normal_it3
    python pressure_to_lattice.py feet/heel_pain.csv --cell-mm 4 --mode comfort --iteration 3 --out heel_pain

Outputs: `<out>.stl`, `<out>_maps.png`, `<out>_report.json`.

## Printing

TPU 85A–95A · 0.4 mm nozzle · 0 % slicer infill, no top/bottom layers (the lattice *is* the part) · no supports (gyroid is self-supporting) · 20–30 mm/s.
