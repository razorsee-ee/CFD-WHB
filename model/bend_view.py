"""Upper bend |U| (mid-width) of a case with optional fin centre lines. usage: bendview.py out.png case_dir 'off:R:tail,...' [title]"""
import sys, re, math
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri
sys.path.insert(0, "/home/user/CFD-WHB/model"); import geometry as g
exec(open("/home/user/CFD-WHB/model/make_case_of14.py").read().split("def vane_points")[1].split("VANES = []")[0].join(["def vane_points", ""]), globals()) if False else None
src = open("/home/user/CFD-WHB/model/make_case_of14.py").read()
code = "def vane_points" + src.split("def vane_points")[1].split("\nVANES = []")[0]
exec(code, {"math": math, "g": g}, ns := {})
def latest(c): return max((p for p in c.iterdir() if p.is_dir() and re.fullmatch(r"[0-9.e+-]+", p.name) and float(p.name) > 0), key=lambda p: float(p.name))
def read(p):
    txt = p.read_text(errors="replace"); m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", txt)
    n, b = int(m.group(2)), txt[m.end():]
    if m.group(1) == "vector": return np.array([[float(v) for v in s.split()] for s in re.findall(r"\(([^()]+)\)", b)[:n]])
    return np.array([float(v) for v in b.split(")")[0].split()[:n]])
c = Path(sys.argv[2]); t = latest(c); C, U = read(t / "C"), read(t / "U")
x, y, z = C.T; sel = (y > 0) & (y < g.W / 12 * 1.01) & (x > -8) & (x < 6) & (z > 25) & (z < 42)
px, pz, Us = x[sel], z[sel], U[sel]
fig, ax = plt.subplots(figsize=(9, 10))
tri = mtri.Triangulation(px, pz); xt, zt = px[tri.triangles], pz[tri.triangles]
tri.set_mask(np.max(np.hypot(xt - np.roll(xt, 1, 1), zt - np.roll(zt, 1, 1)), axis=1) > 0.6)
cs = ax.tricontourf(tri, np.clip(np.linalg.norm(Us, axis=1), 0, 24.9), np.linspace(0, 25, 26), cmap="viridis")
plt.colorbar(cs, ax=ax, label="|U|, м/с")
gx, gz = np.meshgrid(np.arange(-7, 5, 0.45), np.arange(26, 41, 0.45))
ux = mtri.LinearTriInterpolator(tri, Us[:, 0])(gx, gz); uz = mtri.LinearTriInterpolator(tri, Us[:, 2])(gx, gz)
ax.quiver(gx, gz, ux, uz, color="w", scale=500, width=0.002)
for it in filter(None, sys.argv[3].split(",")):
    o, r, tl = map(float, it.split(":")); pts = ns["vane_points"](o, r, tl, 0.05)[0]
    ax.plot(*zip(*pts), c="red", lw=4)
ax.set_aspect("equal"); ax.set_xlim(-7, 5); ax.set_ylim(26, 41)
ax.set_title(sys.argv[4] if len(sys.argv) > 4 else c.name + f" ({len(C)/1e3:.0f} тыс. ячеек)")
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=90)
