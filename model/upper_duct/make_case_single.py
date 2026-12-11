"""Stand-alone HC cyclone case from single_geom.py output, built on make_case_upper.sh.
Inlet: timeVaryingMappedFixedValue profile (U, k, omega) sampled from a full-system VTK on the furnace window plane.
Usage: python3 -I make_case_single.py GEOM_DIR FULL_VTK CASE [FTH]"""
import sys, os, subprocess, re
import numpy as np
geo, full, C = sys.argv[1:4]; FTH = sys.argv[4] if len(sys.argv) > 4 else "0.25"
here = os.path.dirname(os.path.abspath(__file__))
env = dict(os.environ, FINE="0", FTH=FTH)
subprocess.run(["bash", os.path.join(here, "make_case_upper.sh"), C, os.path.join(geo, "patches"), "0.3"], check=True, env=env)
W = np.load(os.path.join(geo, "window.npz"))
# background box and inside point
lo, hi = (-6.6, -3.1, 41.4), (7.6, 8.8, 62.9)
n = [max(1, round((h - l) / 0.3)) for l, h in zip(lo, hi)]
bm = open(os.path.join(C, "system/blockMeshDict")).read()
bm = re.sub(r"vertices \(.*?\);", "vertices ( " + " ".join(f"({x} {y} {z})" for x, y, z in [
    (lo[0], lo[1], lo[2]), (hi[0], lo[1], lo[2]), (hi[0], hi[1], lo[2]), (lo[0], hi[1], lo[2]),
    (lo[0], lo[1], hi[2]), (hi[0], lo[1], hi[2]), (hi[0], hi[1], hi[2]), (lo[0], hi[1], hi[2])]) + " );", bm, flags=re.S)
bm = re.sub(r"\(\d+ \d+ \d+\) simpleGrading", f"({n[0]} {n[1]} {n[2]}) simpleGrading", bm)
open(os.path.join(C, "system/blockMeshDict"), "w").write(bm)
sh = open(os.path.join(C, "system/snappyHexMeshDict")).read()
sh = sh.replace("insidePoint (9.1501 3.2501 50.001);", "insidePoint (0.0011 1.8011 50.001);")
sh = sh.replace('    vfz1   {', '''    vf     { type triSurface; file "vortex_finder.stl"; }
    cz     { type cylinder; point1 (0 0 41.7); point2 (0 0 56.2); radius 2.6; }
    core   { type cylinder; point1 (-0.05 0.1 46.5); point2 (-0.05 0.1 58.5); radius 1.2; }
    op     { type cylinder; point1 (-0.10 0.215 56.0); point2 (-0.10 0.215 62.6); radius 1.2; }
    vfz1   {''', 1)
sh = re.sub(r"    refinementRegions.*?\n    \}\n", """    refinementRegions
    {
        cz   { mode inside; level 2; }
        op   { mode inside; level 2; }
        core { mode inside; level 3; }
        vf   { mode distance; levels ((0.10 3)); }
    }
""", sh, flags=re.S)
sh = sh.replace("        walls  { level (1 1); patchInfo { type wall; } }", "        walls  { level (2 2); patchInfo { type wall; } }")
sh = sh.replace("        inlet  { level (0 0);", "        inlet  { level (2 2);").replace("        outlet { level (0 0);", "        outlet { level (1 1);")
sh = sh.replace("maxLocalCells 2000000;", "maxLocalCells 6000000;")
open(os.path.join(C, "system/snappyHexMeshDict"), "w").write(sh)
os.system(f"cp {geo}/patches/vortex_finder.stl {C}/constant/geometry/")
# single damping zone (HC)
cz = open(os.path.join(C, "system/createZonesDict")).read(); cz = cz[:cz.index("damp2")]; open(os.path.join(C, "system/createZonesDict"), "w").write(cz)
fm = open(os.path.join(C, "constant/fvModels")).read(); fm = fm[:fm.index("damp2")]; open(os.path.join(C, "constant/fvModels"), "w").write(fm)
# inlet profile: grid on the window plane, sampled from the full run
import pyvista as pv
vol = pv.read(full).cell_data_to_point_data()
Po, Pi = W["P_out"], W["P_in"]; nw = W["nw"]
s = np.linspace(0.02, 0.98, 25); z = np.linspace(W["z0"] + 0.03, W["z1"] - 0.03, 40)
S, Z = np.meshgrid(s, z); xy = Po[None, :] + S.ravel()[:, None] * (Pi - Po)[None, :]
pts = np.c_[xy, Z.ravel()] - 0.02 * nw          # just inside the duct
smp = pv.PolyData(pts).sample(vol)
U, k, om = smp["U"], smp["k"], smp["omega"]
Q = float(np.mean(-(U @ nw))) * np.linalg.norm(Pi - Po) * (W["z1"] - W["z0"])
print(f"mapped inlet: {len(pts)} points, flow into the duct ~{Q:.1f} m3/s, valid {smp['vtkValidPointMask'].mean():.2f}")
bd = os.path.join(C, "constant/boundaryData/inlet"); os.makedirs(bd + "/0", exist_ok=True)
def wv(path, arr, vec):
    with open(path, "w") as f:
        f.write(f"{len(arr)}\n(\n")
        for a in arr: f.write("(" + " ".join(f"{x:.6g}" for x in a) + ")\n" if vec else f"{a:.6g}\n")
        f.write(")\n")
wv(bd + "/points", pts, True); wv(bd + "/0/U", U, True); wv(bd + "/0/k", np.maximum(k, 1e-4), False); wv(bd + "/0/omega", np.maximum(om, 1e-2), False)
for fld, bc in [("U", "inlet  { type timeVaryingMappedFixedValue; offset (0 0 0); setAverage off; }"),
                ("k", "inlet  { type timeVaryingMappedFixedValue; offset 0; setAverage off; }"),
                ("omega", "inlet  { type timeVaryingMappedFixedValue; offset 0; setAverage off; }")]:
    f = os.path.join(C, "0", fld); t = open(f).read()
    t = re.sub(r"    inlet  \{[^\n]*\}", "    " + bc, t, count=1); open(f, "w").write(t)
print("case ready", C)
