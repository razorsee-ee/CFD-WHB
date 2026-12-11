"""3D views of an upper-system run (ParaView-style, via pyvista/VTK), from foamToVTK output.
Run: foamPostProcess -solver incompressibleFluid -func wallShearStress|Q|vorticity -latestTime;
     foamToVTK -latestTime -fields '(U p k Q vorticity wallShearStress yPlus)'
     xvfb-run -a python3 render_upper.py CASE TIME OUTDIR"""
import sys, os, math
import numpy as np
import pyvista as pv
case, tm, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
RHO = 0.366
vol = pv.read(os.path.join(case, "VTK", f"{os.path.basename(case.rstrip('/'))}_{tm}.vtk"))
walls = pv.read(os.path.join(case, "VTK", "walls", f"walls_{tm}.vtk"))
outlet = pv.read(os.path.join(case, "VTK", "outlet", f"outlet_{tm}.vtk"))
vol = vol.cell_data_to_point_data()
vol["speed"] = np.linalg.norm(vol["U"], axis=1); vol["p_Pa"] = vol["p"] * RHO
walls = walls.cell_data_to_point_data()
walls["tau_Pa"] = np.linalg.norm(walls["wallShearStress"], axis=1) * RHO
walls["p_Pa"] = walls["p"] * RHO
Y_M = 0.215 + 6.079 / 2
HC, RC = np.array([0.0, 0.0]), np.array([0.0, 2 * Y_M])
SB = dict(title_font_size=14, label_font_size=12, n_labels=5, fmt="%.3g", position_x=0.83, position_y=0.15, vertical=True, height=0.7)
def plotter():
    p = pv.Plotter(off_screen=True, window_size=(1600, 1200)); p.set_background("white"); return p
def save(p, name, cam, title):
    p.add_text(title, font_size=12, color="black"); p.camera_position = cam
    p.add_axes(xlabel="N", ylabel="W", zlabel="Z", color="black")
    p.screenshot(os.path.join(out, name + ".png")); p.close()
c0 = np.array(walls.center)
def cam(az_deg, el_deg, dist, focus=None):
    f = np.array(focus if focus is not None else c0, float)
    a, e = math.radians(az_deg), math.radians(el_deg)
    pos = f + dist * np.array([math.cos(e) * math.cos(a), math.cos(e) * math.sin(a), math.sin(e)])
    return [tuple(pos), tuple(f), (0, 0, 1)]
# azimuth in the model frame: 0 = from north, 90 = from west, 180 = from south, 270 = from east
VIEWS = [("iso_SE", cam(225 + 90, 30, 55)), ("iso_SW", cam(135, 30, 55)), ("iso_NE", cam(-45, 30, 55)),
         ("top", cam(0, 89.9, 60)), ("from_south", cam(180, 5, 55)), ("from_east", cam(270, 5, 55))]
# 1) wall shear stress and wall pressure, several views
TMAX = float(np.percentile(walls["tau_Pa"], 98))
for fld, lab, clim, cm in [("tau_Pa", "wall shear stress, Pa", (0, TMAX), "turbo"), ("p_Pa", "static pressure on walls, Pa", (-300, 900), "viridis")]:
    for vn, cp in VIEWS:
        p = plotter(); p.add_mesh(walls, scalars=fld, clim=clim, cmap=cm, scalar_bar_args=dict(title=lab, **SB))
        save(p, f"walls_{fld}_{vn}", cp, f"{lab} ({vn})")
# 2) close-ups of the cyclone inlets from the inside: walls clipped by a horizontal plane under the roof
for nm, c in [("HC", HC), ("RC", RC)]:
    foc = (c[0] + 4.0, c[1] + (1.5 if nm == "HC" else -1.5), 53.5)
    clip = walls.clip(normal=(0, 0, 1), origin=(0, 0, 55.6), invert=True)
    for vn, cp in [("inside_from_above", [(foc[0] - 1.5, foc[1], 68), (foc[0] - 1.5, foc[1], 53), (1, 0, 0)]),
                   ("outside", cam(60 if nm == "HC" else 120, 25, 13, foc))]:
        p = plotter(); m = clip if "inside" in vn else walls
        p.add_mesh(m, scalars="tau_Pa", clim=(0, TMAX), cmap="turbo", scalar_bar_args=dict(title="wall shear, Pa", **SB))
        sub = m.clip_box(bounds=(foc[0] - 7, foc[0] + 7, foc[1] - 7, foc[1] + 7, 49, 57), invert=False)
        ar = sub.glyph(orient="wallShearStress", scale=False, factor=0.3, tolerance=0.015)
        p.add_mesh(ar, color="black")
        save(p, f"inlet_{nm}_{vn}", cp, f"{nm} inlet: wall shear stress + near-wall flow direction ({vn})")
# 3) streamlines in 3D from both inlets, and the descending duct to the WHB
pts = []
for c, (z0, z1) in [(HC, (52.2, 55.8)), (RC, (52.8, 55.8))]:
    for zz in np.linspace(z0, z1, 8):
        for t in np.linspace(-0.8, 0.8, 6):
            pts.append([c[0] + 5.0, c[1] + (t + 1.0 if c is HC else -(t + 1.0)), zz])
src = pv.PolyData(np.array(pts))
st = vol.streamlines_from_source(src, vectors="U", max_length=2000.0, integration_direction="forward", max_steps=400000, initial_step_length=0.1, terminal_speed=1e-3)
print("streamlines", st.n_points)
for vn, cp in VIEWS:
    p = plotter(); p.add_mesh(walls, color="lightgrey", opacity=0.12)
    p.add_mesh(st.tube(radius=0.03), scalars="speed", clim=(0, 50), cmap="turbo", scalar_bar_args=dict(title="|U|, m/s", **SB))
    save(p, f"streams3d_{vn}", cp, f"Streamlines from both cyclone inlets ({vn})")
# descending duct: seeds across the chamber at z 60
xs, ys = np.meshgrid(np.linspace(-5.6, -3.0, 6), np.linspace(3.2, 7.6, 8)); zs = np.full(xs.size, 60.0)
src2 = pv.PolyData(np.c_[xs.ravel(), ys.ravel(), zs])
st2 = vol.streamlines_from_source(src2, vectors="U", max_length=2000.0, integration_direction="both", max_steps=400000, initial_step_length=0.1, terminal_speed=1e-3)
for vn, cp in [("duct_side", cam(270, 10, 40, (-11, 5.5, 52))), ("duct_iso", cam(250, 35, 42, (-11, 5.5, 52))), ("duct_top", cam(0, 89.9, 40, (-10, 5.5, 52)))]:
    p = plotter(); p.add_mesh(walls, color="lightgrey", opacity=0.12)
    p.add_mesh(st2.tube(radius=0.03), scalars="speed", clim=(0, 40), cmap="turbo", scalar_bar_args=dict(title="|U|, m/s", **SB))
    p.add_mesh(outlet, scalars="speed" if "speed" in outlet.array_names else None, color=None if "speed" in outlet.array_names else "red", opacity=0.6)
    save(p, f"descending_{vn}", cp, f"Merge chamber and descending duct to the WHB ({vn})")
# 4) WHB inlet section: velocity normal to the face, viewed along the duct
outlet = outlet.cell_data_to_point_data()
ang = math.radians(51.0); nrm = np.array([-math.cos(ang), 0, -math.sin(ang)])
outlet["Un"] = outlet["U"] @ nrm
p = plotter(); p.add_mesh(outlet, scalars="Un", cmap="turbo", clim=(0, 24), scalar_bar_args=dict(title="U normal, m/s", **SB))
ar = outlet.glyph(orient="U", scale="Un", factor=0.04, tolerance=0.03); p.add_mesh(ar, color="black")
oc = np.array(outlet.center); save(p, "whb_inlet_face", [tuple(oc - 12 * nrm), tuple(oc), (0, 0, 1)], "WHB inlet section, looking downstream")
# 5) vortex cores: Q-criterion isosurface coloured by speed
for qv in (200.0, 1000.0):
    iso = vol.contour([qv], scalars="Q")
    for vn, cp in VIEWS[:3]:
        p = plotter(); p.add_mesh(walls, color="lightgrey", opacity=0.1)
        p.add_mesh(iso, scalars="speed", clim=(0, 60), cmap="turbo", scalar_bar_args=dict(title="|U|, m/s", **SB))
        save(p, f"vortex_Q{int(qv)}_{vn}", cp, f"Vortex cores, Q = {qv:.0f} 1/s2 ({vn})")
# 6) slices: speed on several vertical and horizontal planes
sl = [vol.slice(normal=(1, 0, 0), origin=(0, 0, 0)), vol.slice(normal=(0, 1, 0), origin=(0, 0, 0)), vol.slice(normal=(0, 1, 0), origin=(0, 2 * Y_M, 0))]
slz = [vol.slice(normal=(0, 0, 1), origin=(0, 0, z)) for z in (45, 48, 51, 54, 60)]
for vn, cp in VIEWS[:3]:
    p = plotter(); p.add_mesh(walls, color="lightgrey", opacity=0.1)
    for s in sl: p.add_mesh(s, scalars="speed", clim=(0, 60), cmap="turbo", scalar_bar_args=dict(title="|U|, m/s", **SB))
    save(p, f"slices_vertical_{vn}", cp, f"Speed on vertical cuts through the cyclone axes ({vn})")
    p = plotter(); p.add_mesh(walls, color="lightgrey", opacity=0.1)
    for s in slz: p.add_mesh(s, scalars="speed", clim=(0, 60), cmap="turbo", scalar_bar_args=dict(title="|U|, m/s", **SB))
    save(p, f"slices_horizontal_{vn}", cp, f"Speed on horizontal cuts z = 45/48/51/54/60 ({vn})")
print("done", len(os.listdir(out)), "images")
