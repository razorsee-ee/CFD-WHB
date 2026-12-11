"""Gas volume of one cyclone (HC, cyclone 1) for a refined stand-alone run.
Inlet: the furnace window plane of the HC inlet duct (profile mapped from the full-system run).
Outlet: the HC outlet stub + membrane branch, extended straight by EXT_OUT m past the branch end.
Usage: python3 -I single_geom.py OUTDIR -> single_gas.stl, patches/{inlet,outlet,walls}.stl, vortex_finder.stl, window.npz"""
import runpy, sys, os, math
import numpy as np, trimesh
OUT = sys.argv[1]
here = os.path.dirname(os.path.abspath(__file__))
sys.argv = ["x", "/tmp/_sp1"]
sp = runpy.run_path(os.path.join(here, "system_plan.py")); g = sp["g"]
prism = g["prism"]
EXT_OUT = 3.0
core = g["body"] + g["pipe"] - g["vf"]
inlet = prism(sp["inlet_poly"](0.0), g["IN_Z0"], g["IN_Z1"])
cyc = core + inlet - g["vf"] - (g["ramp_steel"] ^ (g["body"] + inlet))
CZ0, CZ1 = 58.0, 62.0
b = sp["branch1"]; b1, b2 = np.array(b[1]), np.array(b[2])
bd = sp["bd"]
ext = prism([list(b1), list(b1 + EXT_OUT * bd), list(b2 + EXT_OUT * bd), list(b2)], CZ0, CZ1)
gas = cyc + prism([list(p) for p in sp["box1"]], g["OUT_Z0"], g["OUT_Z1"]) + prism([list(p) for p in b], CZ0, CZ1) + ext
os.makedirs(os.path.join(OUT, "patches"), exist_ok=True)
def tm(mn):
    gm = mn.to_mesh(); return trimesh.Trimesh(np.array(gm.vert_properties)[:, :3], np.array(gm.tri_verts))
G = tm(gas); G.export(os.path.join(OUT, "single_gas.stl")); tm(g["vf"]).export(os.path.join(OUT, "patches", "vortex_finder.stl"))
# patches
n, c = G.face_normals, G.triangles_center
P_out, P_in = np.array(sp["P_out"]), np.array(sp["P_in"])
t = (P_in - P_out) / np.linalg.norm(P_in - P_out); nw = np.array([t[1], -t[0], 0.0])
if nw[:2] @ (np.array(sp["F"]) - P_out) < 0: nw = -nw            # outward = towards the furnace
inl = (n @ nw > 0.999) & (np.abs((c[:, :2] - P_out) @ nw[:2]) < 1e-3)
e = (b2 - b1) / np.linalg.norm(b2 - b1); no = np.array([-e[1], e[0], 0.0])
if no[:2] @ bd < 0: no = -no
pe = b1 + EXT_OUT * bd
outl = (n @ no > 0.999) & (np.abs((c[:, :2] - pe) @ no[:2]) < 1e-3)
wall = ~(inl | outl)
for nm, sel in [("inlet", inl), ("outlet", outl), ("walls", wall)]:
    G.submesh([np.where(sel)[0]], append=True).export(os.path.join(OUT, "patches", nm + ".stl"))
    print(f"{nm}: {sel.sum()} faces, {G.area_faces[sel].sum():.2f} m2")
np.savez(os.path.join(OUT, "window.npz"), P_out=P_out, P_in=P_in, z0=g["IN_Z0"], z1=g["IN_Z1"], nw=nw, outlet_c=np.r_[pe + 0.5 * (b2 - b1), 60.0])
print(f"gas volume {G.volume:.1f} m3, watertight {G.is_watertight}; bounds {G.bounds.round(2).tolist()}")
