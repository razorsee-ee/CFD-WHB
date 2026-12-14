"""Compare two boiler runs (e.g. bundle dp by Gaddis-Gnielinski x1.0 vs k1d x1.25): fields and differences.

python model/compare_gg.py <case_A> <label_A> <case_B> <label_B> <out_dir>

Images (out_dir):
  cmp_long.png      - mid-width longitudinal section of the boiler part: |U|, T, p_rgh for A, B and A - B
  cmp_bundles.png   - Ux on cross sections (y-z) in the middle of each bundle, A over B, and A - B
  cmp_profiles.png  - width-averaged Ux and T vs height in the gaps before each bundle and after SH I
"""
import os
import sys
from pathlib import Path

os.environ.setdefault("PYVISTA_OFF_SCREEN", "true")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
import pyvista as pv

sys.path.insert(0, str(Path(__file__).resolve().parent))
import geometry as g  # noqa: E402

cA, lA, cB, lB, out = sys.argv[1:6]
out = Path(out)
out.mkdir(parents=True, exist_ok=True)
NAMES = {"EVAP": "EVAP", "SH1": "SH IIIb", "SH2": "SH IIIa", "SH3": "SH II", "SH4": "SH I"}


def load(c):
    c = Path(c).resolve()
    (c / "case.foam").touch()
    rd = pv.OpenFOAMReader(str(c / "case.foam"))
    rd.disable_all_patch_arrays()
    rd.enable_patch_array("internalMesh")
    rd.set_active_time_value(rd.time_values[-1])
    rd.cell_to_point_creation = False
    m = rd.read()["internalMesh"]
    m.cell_data["T_C"] = m.cell_data["T"] - 273.15
    m.cell_data["Umag"] = np.linalg.norm(m.cell_data["U"], axis=1)
    m.cell_data["Ux"] = m.cell_data["U"][:, 0]
    return m


A, B = load(cA), load(cB)
X0, X1 = g.X_APEX - 2.5, g.X_RIGHT + 1.5


def cut(m, normal, origin, a, b, fields):
    s = m.slice(normal=normal, origin=origin).cell_data_to_point_data()
    P = s.points
    return P[:, a], P[:, b], s.triangulate().faces.reshape(-1, 4)[:, 1:], {f: s.point_data[f] for f in fields}


def tri_plot(ax, x, y, tris, v, lev, cmap):
    tr = mtri.Triangulation(x, y, tris)
    return ax.tricontourf(tr, v, levels=lev, cmap=cmap, extend="both")


def bundle_boxes(ax):
    for n, x0, x1 in g.BUNDLES:
        ax.add_patch(plt.Rectangle((x0, g.Z_HOP), x1 - x0, g.Z_CEIL - g.Z_HOP, fill=False,
                                   ec="lime" if n == "EVAP" else "w", lw=0.8))


# ---- 1. longitudinal mid-width: A, B, A-B
F = ["Umag", "T_C", "p_rgh", "Ux"]
sa = cut(A, "y", (0, 0, 0), 0, 2, F)
sb = cut(B, "y", (0, 0, 0), 0, 2, F)
# interpolate B onto A's points (same mesh in practice; nearest-cell probe keeps it general)
pts = np.c_[sa[0], np.zeros_like(sa[0]), sa[1]]
pb = pv.PolyData(pts).sample(B.cell_data_to_point_data())
rows = [("Umag", "|U|, m/s", np.linspace(0, 16, 33), "viridis", 3.0),
        ("T_C", "T, °C", np.linspace(600, 740, 29), "inferno", 15.0),
        ("p_rgh", "p_rgh, Pa", None, "coolwarm", 25.0)]
fig, axs = plt.subplots(3, 3, figsize=(21, 13), constrained_layout=True)
for r, (f, lab, lev, cm, dmax) in enumerate(rows):
    va, vb = sa[3][f], pb.point_data[f]
    if lev is None:
        lo, hi = np.percentile(np.r_[va, vb], [2, 98])
        lev = np.linspace(lo, hi, 33)
    for c, (v, t) in enumerate(((va, lA), (vb, lB))):
        ax = axs[r, c]
        cs = tri_plot(ax, sa[0], sa[1], sa[2], v, lev, cm)
        ax.set_title(f"{t}: {lab}")
        fig.colorbar(cs, ax=ax, shrink=0.85)
    ax = axs[r, 2]
    cs = tri_plot(ax, sa[0], sa[1], sa[2], va - vb, np.linspace(-dmax, dmax, 25), "RdBu_r")
    ax.set_title(f"difference {lA} − {lB}: {lab}")
    fig.colorbar(cs, ax=ax, shrink=0.85)
    for ax in axs[r]:
        ax.set_xlim(X0, X1)
        ax.set_ylim(g.Z_HOP - 9.5, g.Z_CEIL + 0.3)
        ax.set_aspect("equal")
        ax.set_facecolor("0.85")
        bundle_boxes(ax)
        ax.set_xlabel("x, m (gas flow)")
        ax.set_ylabel("z, m")
fig.suptitle(f"Boiler, longitudinal section at mid-width: {lA} vs {lB}", fontsize=15)
fig.savefig(out / "cmp_long.png", dpi=110)
plt.close(fig)

# ---- 2. Ux on y-z sections in the middle of each bundle
nb = len(g.BUNDLES)
fig, axs = plt.subplots(3, nb, figsize=(4.2 * nb, 13), constrained_layout=True)
lev = np.linspace(-2, 14, 33)
for i, (n, x0, x1) in enumerate(g.BUNDLES):
    xm = 0.5 * (x0 + x1)
    s1 = cut(A, "x", (xm, 0, 0), 1, 2, ["Ux"])
    p2 = pv.PolyData(np.c_[np.full_like(s1[0], xm), s1[0], s1[1]]).sample(B.cell_data_to_point_data())
    for r, (v, t) in enumerate(((s1[3]["Ux"], lA), (p2.point_data["Ux"], lB))):
        ax = axs[r, i]
        cs = tri_plot(ax, s1[0], s1[1], s1[2], v, lev, "viridis")
        ax.set_title(f"{NAMES[n]} (x {xm:.1f} m): {t}", fontsize=10)
    ax = axs[2, i]
    cd = tri_plot(ax, s1[0], s1[1], s1[2], s1[3]["Ux"] - p2.point_data["Ux"], np.linspace(-2, 2, 21), "RdBu_r")
    ax.set_title(f"{NAMES[n]}: Ux {lA} − {lB}", fontsize=10)
    for r in range(3):
        axs[r, i].axhline(g.Z_HOP, color="w", lw=0.8, ls="--")
        axs[r, i].set_aspect("equal")
        axs[r, i].set_facecolor("0.85")
        axs[r, i].set_xlabel("y, m (width)")
    axs[0, i].set_ylabel("z, m")
fig.colorbar(cs, ax=axs[:2, :].ravel().tolist(), shrink=0.6, label="Ux, m/s")
fig.colorbar(cd, ax=axs[2, :].ravel().tolist(), shrink=0.8, label="ΔUx, m/s")
fig.suptitle(f"Gas velocity through the bundles (cross sections, dashed = bundle bottom): {lA} vs {lB}", fontsize=14)
fig.savefig(out / "cmp_bundles.png", dpi=110)
plt.close(fig)

# ---- 3. width-averaged profiles in the gaps
gaps = [(f"before {NAMES[n]}", x0 - 0.2) for n, x0, _ in g.BUNDLES] + [("after SH I", g.BUNDLES[-1][2] + 0.3)]
fig, axs = plt.subplots(2, len(gaps), figsize=(3.4 * len(gaps), 9), sharey=True, constrained_layout=True)
zz = np.linspace(g.Z_HOP - 8.5, g.Z_CEIL - 0.05, 120)
yy = np.linspace(-g.W / 2 + 0.05, g.W / 2 - 0.05, 25)
for i, (lab, xg) in enumerate(gaps):
    Y, Z = np.meshgrid(yy, zz)
    pts = pv.PolyData(np.c_[np.full(Y.size, xg), Y.ravel(), Z.ravel()])
    for m, t, col in ((A, lA, "C0"), (B, lB, "C1")):
        s = pts.sample(m.cell_data_to_point_data())
        ok = s.point_data["vtkValidPointMask"].reshape(Z.shape).astype(bool)
        for r, f in enumerate(("Ux", "T_C")):
            v = np.where(ok, s.point_data[f].reshape(Z.shape), np.nan)
            axs[r, i].plot(np.nanmean(v, axis=1), zz, col, lw=2, label=t)
    for r in range(2):
        axs[r, i].axhline(g.Z_HOP, color="k", lw=0.8, ls="--")
        axs[r, i].grid(alpha=0.3)
    axs[0, i].set_title(lab)
    axs[0, i].axvline(0, color="k", lw=0.5)
    axs[0, i].set_xlabel("Ux width-mean, m/s")
    axs[1, i].set_xlabel("T width-mean, °C")
axs[0, 0].set_ylabel("z, m")
axs[1, 0].set_ylabel("z, m")
axs[0, 0].legend()
fig.suptitle(f"Profiles over height in the gaps (dashed = bundle bottom; below it = over the hopper): {lA} vs {lB}",
             fontsize=13)
fig.savefig(out / "cmp_profiles.png", dpi=110)
plt.close(fig)
print("done", out)
