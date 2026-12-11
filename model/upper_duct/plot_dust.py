"""Dust-zone maps from track_particles.py (residence-time-weighted particle counts on a 0.25 m grid).
Usage: xvfb-run -a python3 plot_dust.py RESULT_DIR OUTDIR [WALLS_VTK]"""
import sys, os, math
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
res, out = sys.argv[1], sys.argv[2]; wv = sys.argv[3] if len(sys.argv) > 3 else None
os.makedirs(out, exist_ok=True)
r = np.load(os.path.join(res, "tracks_result.npz"))
dens, lo, h, sizes = r["dens"], r["grid_lo"], float(r["grid_h"]), r["sizes"] * 1e6
GROUPS = [("fine 10-20 um", (10, 20)), ("mid 30-50 um", (30, 40, 50)), ("coarse 75-150 um", (75, 100, 150))]
def grp(sel): return dens[[i for i, s in enumerate(sizes) if round(s) in sel]].sum(0)
nx, ny, nz = dens.shape[1:]
xs, ys, zs = lo[0] + h * (np.arange(nx) + 0.5), lo[1] + h * (np.arange(ny) + 0.5), lo[2] + h * (np.arange(nz) + 0.5)
Y_M = 0.215 + 6.079 / 2
# vertical slabs through each cyclone axis (looking north: east right) and plan slabs
fig, axs = plt.subplots(len(GROUPS), 2, figsize=(14, 16), dpi=110)
for gi, (gname, sel) in enumerate(GROUPS):
    D = grp(sel)
    for ci, (cn, yc) in enumerate([("RC", 2 * Y_M), ("HC", 0.0)]):
        pass
    # x-slab |x| < 1 m (through both axes), project over x
    jx = np.abs(xs) < 1.0; S = D[jx].sum(0)          # (ny, nz)
    ax = axs[gi, 0]; S = np.where(S > 0, S, np.nan)
    im = ax.pcolormesh(-ys, zs, S.T, norm=LogNorm(vmin=max(1, np.nanpercentile(S, 5)), vmax=np.nanmax(S)), cmap="inferno_r", shading="auto")
    ax.set_aspect("equal"); ax.set_title(f"{gname}: slab |x| < 1 m through both cyclone axes"); ax.set_xlabel("east, m (RC left, HC right)"); ax.set_ylabel("z, m")
    fig.colorbar(im, ax=ax, shrink=0.8, label="particle residence (count)")
    jz = (zs > 52) & (zs < 56.1); S2 = D[:, :, jz].sum(2); S2 = np.where(S2 > 0, S2, np.nan)
    ax = axs[gi, 1]
    im = ax.pcolormesh(-ys, xs, S2, norm=LogNorm(vmin=max(1, np.nanpercentile(S2, 5)), vmax=np.nanmax(S2)), cmap="inferno_r", shading="auto")
    ax.set_aspect("equal"); ax.set_title(f"{gname}: plan, z 52-56 (cyclone top)"); ax.set_xlabel("east, m"); ax.set_ylabel("north, m"); ax.set_ylim(-4, 13)
    fig.colorbar(im, ax=ax, shrink=0.8, label="particle residence (count)")
fig.tight_layout(); fig.savefig(os.path.join(out, "dust_zones_2d.png"), bbox_inches="tight"); plt.close(fig)
# grade chart
g = np.genfromtxt(os.path.join(res, "grade.csv"), delimiter=",", names=True)
fig, ax = plt.subplots(figsize=(8, 5), dpi=120)
left = g["captured_"] + g["escaped_"]
ax.plot(g["size_um"], 100 * g["escaped_"] / np.maximum(left, 1e-9), "o-", label="escaped / (escaped + captured)")
ax.plot(g["size_um"], g["still_inside_"], "s--", color="gray", label="still circulating at the end, % of injected")
ax.set_xscale("log"); ax.set_xlabel("particle size, um"); ax.set_ylabel("%"); ax.grid(alpha=0.3, which="both"); ax.legend()
ax.set_title("Carry-over to the WHB by size (one-way tracking in the damped gas field)")
fig.savefig(os.path.join(out, "grade_efficiency.png"), bbox_inches="tight"); plt.close(fig)
# 3D: isosurfaces of residence for each group
if wv:
    import pyvista as pv
    walls = pv.read(wv)
    for gname, sel in GROUPS:
        D = grp(sel); img = pv.ImageData(dimensions=(nx + 1, ny + 1, nz + 1), spacing=(h, h, h), origin=tuple(lo))
        img.cell_data["c"] = D.ravel(order="F"); img = img.cell_data_to_point_data()
        lv = np.percentile(D[D > 0], [60, 85, 97])
        for vn, cp in [("iso", [(-25, -30, 75), (0, 3.25, 50), (0, 0, 1)]), ("side", [(0, -45, 51), (0, 3.25, 51), (0, 0, 1)])]:
            p = pv.Plotter(off_screen=True, window_size=(1400, 1100)); p.set_background("white")
            p.add_mesh(walls, color="lightgrey", opacity=0.12)
            for k, (l, op) in enumerate(zip(lv, (0.15, 0.35, 0.8))):
                iso = img.contour([l], scalars="c")
                if iso.n_points: p.add_mesh(iso, color=("#fdd49e", "#fc8d59", "#b30000")[k], opacity=op)
            p.add_text(f"Dust zones, {gname}: residence iso-levels (60/85/97th pct)", font_size=12, color="black")
            p.camera_position = cp; p.screenshot(os.path.join(out, f"dust3d_{gname.split()[0]}_{vn}.png")); p.close()
print("ok")
