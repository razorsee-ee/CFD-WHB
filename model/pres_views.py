"""Presentation-style 3D views of a boiler case (pyvista, offscreen).

python model/pres_views.py <case_dir> <out_dir> [--title "..."]

Writes p01..p08 PNGs: streamtubes coloured by temperature and by speed (several angles), temperature slices,
velocity slices through the bundles, a close-up of the boiler part, a ghost shell of the whole gas path.
"""
import argparse
import os
import sys
from pathlib import Path

os.environ.setdefault("PYVISTA_OFF_SCREEN", "true")
import numpy as np
import pyvista as pv

sys.path.insert(0, str(Path(__file__).resolve().parent))
import geometry as g  # noqa: E402

pv.OFF_SCREEN = True
ap = argparse.ArgumentParser()
ap.add_argument("case")
ap.add_argument("out")
ap.add_argument("--title", default="")
a = ap.parse_args()
case = Path(a.case).resolve()
out = Path(a.out)
out.mkdir(parents=True, exist_ok=True)
(case / "case.foam").touch()
rd = pv.OpenFOAMReader(str(case / "case.foam"))
rd.disable_all_patch_arrays()
rd.enable_patch_array("internalMesh")
rd.set_active_time_value(rd.time_values[-1])
rd.cell_to_point_creation = True
mesh = rd.read()["internalMesh"]
mesh["speed, m/s"] = np.linalg.norm(mesh.point_data["U"], axis=1)
mesh["T, °C"] = mesh.point_data["T"] - 273.15
mesh.set_active_vectors("U")
shell = mesh.extract_surface(algorithm="dataset_surface")
edges = shell.extract_feature_edges(25)
WIN = (2400, 1600)
SB = dict(title_font_size=24, label_font_size=20, fmt="%.0f", vertical=True, position_x=0.88, position_y=0.25,
          height=0.5, width=0.035, color="black")
T_RANGE = (600, 745)
U_RANGE = (0, 20)


def plotter():
    p = pv.Plotter(off_screen=True, window_size=WIN)
    p.set_background("white", top="#dfe8f2")
    p.enable_anti_aliasing("ssaa")
    return p


def frame(p, ghost=0.08):
    p.add_mesh(shell, color="#9aa7b5", opacity=ghost, smooth_shading=True)
    p.add_mesh(edges, color="#2b3440", line_width=1.5)
    for n, x0, x1 in g.BUNDLES:
        box = pv.Box((x0, x1, -g.W / 2, g.W / 2, g.Z_HOP, g.Z_CEIL))
        p.add_mesh(box, color="#3aa655" if n == "EVAP" else "#b8c2cc", opacity=0.25, smooth_shading=True)
        p.add_mesh(box.extract_feature_edges(80), color="#556070", line_width=1)


def cam(p, vec, zoom=1.2, up=(0, 0, 1), focus=None):
    p.view_vector(vec, viewup=up)
    p.reset_camera()
    if focus is not None:
        p.set_focus(focus)
    p.camera.zoom(zoom)


def title(p, txt):
    if a.title or txt:
        p.add_text(f"{a.title}\n{txt}" if a.title else txt, position="upper_left", font_size=14, color="black")


# streamlines from the inlet plane
seed_pts = []
for s in np.linspace(0.06, 0.94, 12):
    px = g.INLET_INNER[0] + s * (g.INLET_OUTER[0] - g.INLET_INNER[0])
    pz = g.INLET_INNER[1] + s * (g.INLET_OUTER[1] - g.INLET_INNER[1])
    for yy in np.linspace(-g.W / 2 + 0.25, g.W / 2 - 0.25, 12):
        seed_pts.append((px + 0.4, yy, pz - 0.4))
st = mesh.streamlines_from_source(pv.PolyData(np.array(seed_pts)), vectors="U", max_length=300.0,
                                  integration_direction="forward", initial_step_length=0.2, max_steps=30000)
tubes = st.tube(radius=0.045)

views = [("p01_streams_T_iso", "T, °C", T_RANGE, "inferno", (-0.9, -1.5, 0.8), "Gas paths coloured by temperature"),
         ("p02_streams_U_iso", "speed, m/s", U_RANGE, "turbo", (-0.9, -1.5, 0.8), "Gas paths coloured by speed"),
         ("p03_streams_T_back", "T, °C", T_RANGE, "inferno", (1.0, 1.4, 0.7), "Gas paths, view from the outlet side"),
         ("p04_streams_U_side", "speed, m/s", U_RANGE, "turbo", (0, -1, 0.05), "Gas paths, side view")]
for name, f, rng, cmap, vec, txt in views:
    p = plotter()
    frame(p)
    p.add_mesh(tubes, scalars=f, clim=rng, cmap=cmap, smooth_shading=True, scalar_bar_args=dict(title=f, **SB))
    cam(p, vec, 1.25)
    title(p, txt)
    p.screenshot(out / f"{name}.png")
    p.close()

# temperature on the mid-width plane, opaque, inside a faint shell
p = plotter()
frame(p, 0.04)
sl = mesh.slice(normal="y", origin=(0, 0, 0))
p.add_mesh(sl, scalars="T, °C", clim=T_RANGE, cmap="inferno", scalar_bar_args=dict(title="T, °C", **SB))
cam(p, (-0.9, -1.5, 0.8), 1.25)
title(p, "Gas temperature on the mid-width plane")
p.screenshot(out / "p05_T_slices.png")
p.close()

# velocity through the bundles: x-slices in each gap + mid-width plane in the boiler part
p = plotter()
frame(p, 0.05)
box = mesh.clip_box((g.X_APEX - 3, g.X_RIGHT + 3, -10, 10, 0, 25), invert=False)
mid = box.slice(normal="y", origin=(0, 0, 0))
p.add_mesh(mid, scalars="speed, m/s", clim=(0, 14), cmap="turbo", opacity=0.95,
           scalar_bar_args=dict(title="speed, m/s", **SB))
for n, x0, x1 in g.BUNDLES:
    sl = mesh.slice(normal="x", origin=(x0 - 0.15, 0, 0))
    p.add_mesh(sl, scalars="speed, m/s", clim=(0, 14), cmap="turbo", opacity=0.8, show_scalar_bar=False)
cam(p, (-1.0, -1.2, 0.6), 1.9, focus=((g.X_APEX + g.X_RIGHT) / 2, 0, g.Z_HOP - 1))
title(p, "Speed in the boiler: mid-width plane and the gap before each bundle")
p.screenshot(out / "p06_boiler_speed.png")
p.close()

# close-up of the boiler part with streamtubes by temperature
p = plotter()
frame(p, 0.06)
clip = tubes.clip_box((g.X_APEX - 4, g.X_OUT + 6, -10, 10, -5, 25), invert=False)
p.add_mesh(clip, scalars="T, °C", clim=(600, 720), cmap="inferno", smooth_shading=True,
           scalar_bar_args=dict(title="T, °C", **SB))
cam(p, (-0.7, -1.3, 0.9), 1.9, focus=((g.X_APEX + g.X_RIGHT) / 2, 0, g.Z_HOP))
title(p, "Boiler part: gas through and under the bundles")
p.screenshot(out / "p07_boiler_streams.png")
p.close()

# top view
p = plotter()
frame(p)
p.add_mesh(tubes, scalars="speed, m/s", clim=U_RANGE, cmap="turbo", smooth_shading=True,
           scalar_bar_args=dict(title="speed, m/s", **SB))
cam(p, (0, 0, 1), 1.5, up=(0, 1, 0))
title(p, "Gas paths, view from above")
p.screenshot(out / "p08_streams_top.png")
p.close()
print("done", out)
