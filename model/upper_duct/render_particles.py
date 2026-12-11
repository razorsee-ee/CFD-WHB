"""Particle trajectories, particle-cloud snapshots and jet streamlines (3D, pyvista).
Usage: xvfb-run -a python3 render_particles.py TRACK_DIR CASE TIME OUTDIR"""
import sys, os, math
import numpy as np
import pyvista as pv
trk, case, tm, out = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
name = os.path.basename(case.rstrip("/"))
walls = pv.read(os.path.join(case, "VTK", "walls", f"walls_{tm}.vtk"))
vol = pv.read(os.path.join(case, "VTK", f"{name}_{tm}.vtk")).cell_data_to_point_data()
vol["speed"] = np.linalg.norm(vol["U"], axis=1)
jetp = os.path.join(case, "VTK", "jet", f"jet_{tm}.vtk"); jet = pv.read(jetp) if os.path.exists(jetp) else None
c0 = np.array([1.0, 3.25, 51.0])
def cam(az, el, dist, f=None):
    f = np.array(c0 if f is None else f, float); a, e = math.radians(az), math.radians(el)
    return [tuple(f + dist * np.array([math.cos(e) * math.cos(a), math.cos(e) * math.sin(a), math.sin(e)])), tuple(f), (0, 0, 1)]
VIEWS = [("iso_SE", cam(315, 25, 38)), ("iso_SW", cam(135, 25, 38)), ("from_south", cam(180, 3, 36)), ("top", cam(0, 89.9, 40))]
SB = dict(title_font_size=14, label_font_size=12, n_labels=5, position_x=0.85, position_y=0.15, vertical=True, height=0.7)
def P():
    p = pv.Plotter(off_screen=True, window_size=(1600, 1200)); p.set_background("white"); p.add_mesh(walls, color="lightgrey", opacity=0.12); return p
def shot(p, fn, title, cp):
    p.add_text(title, font_size=12, color="black"); p.add_axes(xlabel="N", ylabel="W", zlabel="Z", color="black")
    p.camera_position = cp; p.screenshot(os.path.join(out, fn)); p.close()
# 1) trajectories by size group
T = np.load(os.path.join(trk, "trajectories.npz")); tr, dd = T["traj"], T["d"] * 1e6   # tr: (nt, np, 3)
def lines_for(sel, maxn=60):
    idx = np.where(sel)[0][:maxn]; polys = []
    for i in idx:
        q = tr[:, i]; q = q[~np.isnan(q[:, 0])]
        if len(q) > 2: l = pv.lines_from_points(q); l["t"] = np.arange(len(q)) * float(T["dt"]); l["size_um"] = np.full(len(q), dd[i]); polys.append(l)
    return pv.merge(polys) if polys else None
GROUPS = [("fine_10-20um", (dd <= 20)), ("mid_30-50um", (dd >= 30) & (dd <= 50)), ("coarse_75-150um", dd >= 75)]
for gname, sel in GROUPS:
    L = lines_for(sel)
    if L is None: continue
    for vn, cp in VIEWS:
        p = P(); p.add_mesh(L.tube(radius=0.03), scalars="t", cmap="viridis", clim=(0, 8), scalar_bar_args=dict(title="time, s", fmt="%.0f", **SB))
        if jet is not None: p.add_mesh(jet, color="red")
        shot(p, f"traj_{gname}_{vn}.png", f"Particle paths {gname.replace('_', ' ')} (colour = time since injection) ({vn})", cp)
# all sizes together, coloured by size
L = lines_for(np.ones(len(dd), bool), maxn=240)
if L is not None:
    for vn, cp in VIEWS:
        p = P(); p.add_mesh(L.tube(radius=0.025), scalars="size_um", cmap="plasma", clim=(10, 150), log_scale=True, scalar_bar_args=dict(title="size, um", fmt="%.0f", **SB))
        shot(p, f"traj_all_{vn}.png", f"Particle paths, all sizes ({vn})", cp)
# 2) particle cloud snapshots
S = np.load(os.path.join(trk, "snapshots.npz")); d = S["d"] * 1e6
for key in sorted([k for k in S.files if k.startswith("P_")], key=lambda k: float(k[2:])):
    ts = key[2:]; Pp, st = S[key], S["S_" + ts]; a = st == 0
    cloud = pv.PolyData(Pp[a]); cloud["size_um"] = d[a]
    for vn, cp in VIEWS[:3]:
        p = P(); p.add_mesh(cloud, scalars="size_um", cmap="plasma", clim=(10, 150), log_scale=True, point_size=4, render_points_as_spheres=True,
                            scalar_bar_args=dict(title="size, um", fmt="%.0f", **SB))
        shot(p, f"cloud_t{float(ts):04.1f}s_{vn}.png", f"Particles in the system at t = {ts} s ({a.sum()} of {len(a)} still inside) ({vn})", cp)
# 3) jet streamlines and near-jet view
if jet is not None:
    jc = np.array(jet.center)
    seeds = pv.PolyData(jc + np.random.default_rng(0).normal(0, 0.03, (80, 3)))
    st = vol.streamlines_from_source(seeds, vectors="U", max_length=2000.0, integration_direction="forward", max_steps=400000, initial_step_length=0.05, terminal_speed=1e-3)
    for vn, cp in VIEWS + [("jet_close", cam(20, 15, 8, jc + np.array([-1.2, 0, 1.0])))]:
        p = P(); p.add_mesh(st.tube(radius=0.03), scalars="speed", cmap="turbo", clim=(0, 60), scalar_bar_args=dict(title="|U|, m/s", fmt="%.0f", **SB))
        p.add_mesh(jet, color="red")
        shot(p, f"jet_streams_{vn}.png", f"Streamlines from the air jet (HC cone, z 48.8) ({vn})", cp)
    # slice through the jet axis, speed
    sl = vol.slice(normal=(0, 1, 0), origin=jc); slz = vol.slice(normal=(0, 0, 1), origin=jc)
    for vn, cp in [("jet_slice_side", cam(90, 5, 10, jc + np.array([-1.5, 0, 1.0]))), ("jet_slice_top", cam(0, 89.9, 9, jc + np.array([-1.5, 0, 0])))]:
        p = P(); p.add_mesh(sl if "side" in vn else slz, scalars="speed", cmap="turbo", clim=(0, 60), scalar_bar_args=dict(title="|U|, m/s", fmt="%.0f", **SB))
        shot(p, f"{vn}.png", f"Speed around the jet ({vn})", cp)
# 4) general streamlines for this run from the furnace
F = np.array([9.15, 3.2545]); pts = []
for r in np.linspace(0, 3.0, 6):
    n = max(1, int(round(2 * math.pi * r / 0.6)))
    for a in np.linspace(0, 2 * math.pi, n, endpoint=False): pts.append([F[0] + r * math.cos(a), F[1] + r * math.sin(a), 48.5])
st2 = vol.streamlines_from_source(pv.PolyData(np.array(pts)), vectors="U", max_length=2000.0, integration_direction="forward", max_steps=400000, initial_step_length=0.1, terminal_speed=1e-3)
for vn, cp in [("iso_SE", cam(315, 30, 55, (-2, 4, 52))), ("iso_SW", cam(135, 30, 55, (-2, 4, 52))), ("from_east", cam(270, 5, 55, (-2, 4, 52))), ("top", cam(0, 89.9, 60, (-2, 4, 52)))]:
    p = P(); p.add_mesh(st2.tube(radius=0.035), scalars="speed", cmap="turbo", clim=(0, 50), scalar_bar_args=dict(title="|U|, m/s", fmt="%.0f", **SB))
    if jet is not None: p.add_mesh(jet, color="red")
    shot(p, f"streams_main_{vn}.png", f"Main streamlines from the furnace, jet run ({vn})", cp)
print("done", len(os.listdir(out)))
