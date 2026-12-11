"""Streamlines seeded on a grid across the furnace (z = 48.5), 3D views. Same inputs as render_upper.py.
Usage: xvfb-run -a python3 render_furnace_streams.py CASE TIME OUTDIR"""
import sys, os, math
import numpy as np
import pyvista as pv
case, tm, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
vol = pv.read(os.path.join(case, "VTK", f"{os.path.basename(case.rstrip('/'))}_{tm}.vtk")).cell_data_to_point_data()
walls = pv.read(os.path.join(case, "VTK", "walls", f"walls_{tm}.vtk"))
vol["speed"] = np.linalg.norm(vol["U"], axis=1)
F = np.array([9.15, 0.215 + 6.079 / 2]); R = 3.35 - 0.25
pts = []
for r in np.linspace(0.0, R, 7):
    n = max(1, int(round(2 * math.pi * r / 0.55)))
    for a in np.linspace(0, 2 * math.pi, n, endpoint=False):
        pts.append([F[0] + r * math.cos(a), F[1] + r * math.sin(a), 48.5])
src = pv.PolyData(np.array(pts)); print(len(pts), "seeds")
st = vol.streamlines_from_source(src, vectors="U", max_length=2000.0, integration_direction="forward", max_steps=400000, initial_step_length=0.1, terminal_speed=1e-3)
SB = dict(title_font_size=14, label_font_size=12, n_labels=5, fmt="%.0f", position_x=0.85, position_y=0.15, vertical=True, height=0.7)
c0 = np.array(walls.center)
def cam(az, el, dist, f=None):
    f = np.array(c0 if f is None else f, float); a, e = math.radians(az), math.radians(el)
    return [tuple(f + dist * np.array([math.cos(e) * math.cos(a), math.cos(e) * math.sin(a), math.sin(e)])), tuple(f), (0, 0, 1)]
VIEWS = [("iso_SE", cam(315, 30, 55)), ("iso_SW", cam(135, 30, 55)), ("iso_NE", cam(-45, 30, 55)), ("iso_NW", cam(45, 30, 55)),
         ("top", cam(0, 89.9, 60)), ("from_south", cam(180, 5, 55)), ("from_east", cam(270, 5, 55)), ("from_north", cam(0, 5, 55)),
         ("furnace_close", cam(20, 25, 25, (5.5, 3.25, 53)))]
for vn, cp in VIEWS:
    p = pv.Plotter(off_screen=True, window_size=(1600, 1200)); p.set_background("white")
    p.add_mesh(walls, color="lightgrey", opacity=0.12)
    p.add_mesh(st.tube(radius=0.035), scalars="speed", clim=(0, 50), cmap="turbo", scalar_bar_args=dict(title="|U|, m/s", **SB))
    p.add_mesh(src, color="black", point_size=6, render_points_as_spheres=True)
    p.add_text(f"Streamlines from the furnace (seeds at z = 48.5) ({vn})", font_size=12, color="black")
    p.add_axes(xlabel="N", ylabel="W", zlabel="Z", color="black"); p.camera_position = cp
    p.screenshot(os.path.join(out, f"furnace_streams_{vn}.png")); p.close()
print("done")
