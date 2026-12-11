"""Split system_gas.stl into inlet (furnace cut, z = Z_F0), outlet (end of the inclined duct) and walls.
Usage: python3 -I split_patches.py system_gas.stl OUTDIR -> OUTDIR/{inlet,outlet,walls}.stl"""
import sys, os, math
import numpy as np, trimesh
src, out = sys.argv[1], sys.argv[2]
m = trimesh.load(src)
n = m.face_normals; c = m.triangles_center
Z_F0 = 47.0                                        # furnace cut (system_geom.py); diplegs end lower and stay walls
inl = (n[:, 2] < -0.999) & (np.abs(c[:, 2] - Z_F0) < 1e-3)
ang = math.radians(51.0)
nout = np.array([-math.cos(ang), 0.0, -math.sin(ang)])        # duct goes south (-x) and down
proj = c @ nout
outl = (n @ nout > 0.999) & (proj > proj[n @ nout > 0.999].max() - 1e-3)
jet = np.zeros(len(n), bool)
if os.environ.get("JET"):
    jz, jaz = map(float, os.environ["JET"].split()); er = np.array([math.cos(math.radians(jaz)), math.sin(math.radians(jaz)), 0])
    jet = (n @ er > 0.999) & (np.abs(c[:, 2] - jz) < 0.1) & (c @ er > (c @ er)[(n @ er > 0.999) & (np.abs(c[:, 2] - jz) < 0.1)].max() - 1e-3)
wall = ~(inl | outl | jet)
os.makedirs(out, exist_ok=True)
for name, sel in [("inlet", inl), ("outlet", outl), ("walls", wall)] + ([("jet", jet)] if jet.any() else []):
    sub = m.submesh([np.where(sel)[0]], append=True)
    sub.export(os.path.join(out, name + ".stl"))
    print(f"{name}: {sel.sum()} faces, area {m.area_faces[sel].sum():.2f} m2")
print("bounds", m.bounds.round(2).tolist())
