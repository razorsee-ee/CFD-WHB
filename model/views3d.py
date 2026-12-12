"""3D views of a boiler case with pyvista (offscreen): streamlines from the inlet and section planes.

python model/views3d.py <case_dir> [--time <t>] [--mean] [--tag <name>]

Images in the case dir:
  v3_streams_iso.png / v3_streams_side.png - streamlines from the inlet coloured by |U|, bundles as boxes;
  v3_inlet_path.png                       - |U| on planes along the inlet path (inclined duct, shaft, boiler entry)
                                             with in-plane arrows;
  v3_T.png                                - T on the mid-width plane and across the gaps.
"""
import argparse
import os
import re
import sys
from pathlib import Path

os.environ.setdefault("PYVISTA_OFF_SCREEN", "true")
import numpy as np
import pyvista as pv

sys.path.insert(0, str(Path(__file__).resolve().parent))
import geometry as g

pv.OFF_SCREEN = True
ap = argparse.ArgumentParser()
ap.add_argument("case")
ap.add_argument("--time", default="")
ap.add_argument("--mean", action="store_true")
ap.add_argument("--tag", default="")
a = ap.parse_args()
case = Path(a.case).resolve()
sfx = f"_{a.tag}" if a.tag else ""
(case / "case.foam").touch()
rd = pv.OpenFOAMReader(str(case / "case.foam"))
rd.disable_all_patch_arrays()
rd.enable_patch_array("internalMesh")
times = rd.time_values
t = float(a.time) if a.time else times[-1]
rd.set_active_time_value(t)
rd.cell_to_point_creation = True
mesh = rd.read()["internalMesh"]
uN, tN = ("UMean", "TMean") if a.mean else ("U", "T")
mesh["|U|"] = np.linalg.norm(mesh.point_data[uN], axis=1)
mesh["T, °C"] = mesh.point_data[tN] - 273.15
mesh.set_active_vectors(uN)
outline = mesh.extract_surface(algorithm="dataset_surface").extract_feature_edges(25)
SB = dict(title_font_size=14, label_font_size=12, fmt="%.0f", position_x=0.25, width=0.5)
when = "time-averaged" if a.mean else f"t = {t:g}"


def bundles(p):
    for n, x0, x1 in g.BUNDLES:
        p.add_mesh(pv.Box((x0, x1, -g.W / 2, g.W / 2, g.Z_HOP, g.Z_CEIL)), color="lime" if n == "EVAP" else "silver",
                   opacity=0.18, show_edges=False)


def cam_iso(p):
    p.view_vector((-0.9, -1.5, 0.8), viewup=(0, 0, 1))
    p.reset_camera()
    p.camera.zoom(1.25)


def cam_side(p):
    p.view_vector((0, -1, 0), viewup=(0, 0, 1))
    p.reset_camera()
    p.camera.zoom(1.3)


# ---- streamlines from the inlet
x0, z0 = np.mean([g.INLET_INNER, g.INLET_OUTER], axis=0)
seed_pts = []
for s in np.linspace(0.08, 0.92, 9):
    px = g.INLET_INNER[0] + s * (g.INLET_OUTER[0] - g.INLET_INNER[0])
    pz = g.INLET_INNER[1] + s * (g.INLET_OUTER[1] - g.INLET_INNER[1])
    for yy in np.linspace(-g.W / 2 + 0.3, g.W / 2 - 0.3, 9):
        seed_pts.append((px + 0.4, yy, pz - 0.4))     # slightly inside, along the duct axis
seeds = pv.PolyData(np.array(seed_pts))
st = mesh.streamlines_from_source(seeds, vectors=uN, max_length=200.0, integration_direction="forward",
                                  initial_step_length=0.2, max_steps=20000)
tube = st.tube(radius=0.06) if st.n_points else st
for name, cam in (("iso", cam_iso), ("side", cam_side)):
    p = pv.Plotter(off_screen=True, window_size=(1800, 1200))
    p.add_mesh(outline, color="black", line_width=1)
    bundles(p)
    if st.n_points:
        p.add_mesh(tube, scalars="|U|", cmap="turbo", clim=(0, 22), scalar_bar_args=dict(title="speed, m/s", **SB))
    p.add_text(f"{case.name}: streamlines from the inlet ({when})", font_size=12)
    cam(p)
    p.screenshot(case / f"v3_streams_{name}{sfx}.png")
    p.close()

# ---- planes along the inlet path
dx_, dz_ = np.subtract(g.BEND_INNER, g.INLET_INNER)
n_incl = np.array([dx_, 0, dz_]) / np.hypot(dx_, dz_)
mid_incl = np.r_[np.mean([g.INLET_INNER, g.BEND_INNER, g.INLET_OUTER, g.BEND_OUTER], axis=0)[0], 0,
                 np.mean([g.INLET_INNER, g.BEND_INNER, g.INLET_OUTER, g.BEND_OUTER], axis=0)[1]]
planes = [mesh.slice(normal=n_incl, origin=mid_incl),
          mesh.slice(normal="z", origin=(1.85, 0, 30)), mesh.slice(normal="z", origin=(1.85, 0, 24)),
          mesh.slice(normal="x", origin=(g.SHAFT + 1.0, 0, 16)), mesh.slice(normal="x", origin=(g.X_APEX - 0.6, 0, 16))]
p = pv.Plotter(off_screen=True, window_size=(1800, 1300))
p.add_mesh(outline, color="black", line_width=1)
bundles(p)
for k, s in enumerate(planes):
    s = s.clip_box((-50, 50, -50, 50, g.Z_HOP - 3.0 if k >= 3 else -5, 60), invert=False) if k >= 3 else s
    p.add_mesh(s, scalars="|U|", cmap="turbo", clim=(0, 22), show_scalar_bar=(k == 0), lighting=False,
               scalar_bar_args=dict(title="speed, m/s", **SB))
p.add_text(f"{case.name}: |U| on planes along the inlet path ({when})", font_size=12)
cam_iso(p)
p.screenshot(case / f"v3_inlet_path{sfx}.png")
p.close()

# ---- temperature
p = pv.Plotter(off_screen=True, window_size=(1800, 1200))
p.add_mesh(outline, color="black", line_width=1)
mid = mesh.slice(normal="y", origin=(0, 0, 0))
tmin = float(np.floor(np.percentile(mesh["T, °C"], 1) / 10) * 10)
p.add_mesh(mid, scalars="T, °C", cmap="inferno", clim=(tmin, 760), lighting=False, scalar_bar_args=dict(title="T, °C", **SB))
for n, xa, xb in g.BUNDLES[1:]:
    p.add_mesh(mesh.slice(normal="x", origin=(xa - 0.5, 0, 16)), scalars="T, °C", cmap="inferno", clim=(tmin, 760), lighting=False,
               show_scalar_bar=False)
bundles(p)
p.add_text(f"{case.name}: gas temperature ({when})", font_size=12)
cam_iso(p)
p.screenshot(case / f"v3_T{sfx}.png")
p.close()
print("done")
