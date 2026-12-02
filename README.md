# Insole Designer — pressure map → graded lattice insole

MANU 453 · Assignment 3 "Printing data" · Team **The Middle**

**Live web tool (no install):** https://malituzel2524-boop.github.io/insole-designer/
Pick a real person from the CAD WALK dataset (or a foot pattern), set body mass / foot length / activity, choose the iteration → the 3D lattice redraws in the browser, download the STL.

## What is in this repo

| file | what it is |
|---|---|
| `index.html` | the web tool (everything runs in the browser: pressure map → design maps → gyroid lattice → STL) |
| `pressure_to_lattice.py` | the same method as a Python script, higher resolution, for the printed parts |
| `app.py` | Streamlit version of the tool (`streamlit run app.py`) |
| `MUN104L.csv` | pressure template of 104 people (Pataky et al. 2011), 63 × 27 cells, 4 mm, kPa |
| `cadwalk.json` | measured plantar-pressure maps from the **CAD WALK** dataset (Booth et al. 2018, Zenodo 1265420, CC BY-NC-SA): the mean of 55 healthy adults + 14 individual people (median peak-pressure map of 48 steps each), 63 × 27 cells, 4 mm, kPa/4 run-length coded |
| `cadwalk_mean.csv` | the CAD WALK mean map as a plain CSV (kPa) — input for the Python script |
| `cadwalk_extract.py` | how the maps were made from the raw NIfTI files (peak over time, heel-to-toe by centre-of-pressure direction, left feet mirrored, resampled to the 4 mm grid) |
| `feet/*.csv` | example feet made from the template by re-weighting regions (normal, flat foot, high arch, heel pain, forefoot hotspot, big-toe overload) |

## How the design works

1. **Pressure in.** A pressure map of the foot (kPa). Body mass, foot length and activity scale it (standing 0.45 ×, walking 1 ×, running 1.6 ×).
2. **Pressure → lattice density.** Gibson–Ashby: `E* = Es · (ρ*)²`. Comfort mode: soft (low density) under the peaks so the load spreads; support mode: stiff under the peaks.
   Limits: the lattice must not bottom out under the peak (strain ≤ 35 %), walls ≥ 0.8 mm (two nozzle lines), lattice ≤ 50 % solid.
3. **Density → geometry.** Sheet gyroid, `ρ* ≈ 3.1 · t / L` (t = wall, L = cell size). Three iterations:
   - **Iteration 1** – 8 mm cells, the wall thickness follows the pressure: thin walls (soft) where the foot presses hard, thick walls (stiff) where it does not.
   - **Iteration 2** – wall thickness **and** cell size follow the pressure: finer cells (10 → 5 mm) and thinner walls (1.6 → 0.8 mm) under the peaks. One continuous gyroid – the cell size changes smoothly (phase fields), no zones or seams.
   - **Iteration 3** – as iteration 2, and the insole height follows the pressure: 10 mm where the foot presses little → 13.5 mm under the heel and the ball of the foot (more cushioning travel). The cells stretch with the height, so every cell stays whole.
4. **Geometry → STL.** Distance-normalised gyroid (exact wall thickness), one full cell through the local height, 1 mm bottom plate, 1.2 mm perimeter wall, rounded top edge → marching cubes → watertight binary STL, 10–13.5 mm thick.

## Command line

    pip install numpy scipy scikit-image trimesh matplotlib pillow
    python pressure_to_lattice.py MUN104L.csv --cell-mm 4 --foot-len 255 --mass 70 --activity walking --mode comfort --iteration 3 --out normal_it3
    python pressure_to_lattice.py feet/heel_pain.csv --cell-mm 4 --mode comfort --iteration 3 --out heel_pain
    python pressure_to_lattice.py cadwalk_mean.csv --cell-mm 4 --foot-len 255 --mass 70 --activity walking --iteration 3 --out cadwalk_mean_it3

Outputs: `<out>.stl`, `<out>_maps.png`, `<out>_report.json`.

## Printing

TPU 85A–95A · 0.4 mm nozzle · 0 % slicer infill, no top/bottom layers (the lattice *is* the part) · no supports (gyroid is self-supporting) · 20–30 mm/s.
