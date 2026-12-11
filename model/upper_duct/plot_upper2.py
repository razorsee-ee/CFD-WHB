"""More views of the coarse upper-system run: vertical cuts through the cyclone axes (speed, v_theta, U_z, p),
horizontal cuts at several heights, and a pressure breakdown along the path.
Usage: python3 -I plot_upper2.py CASE TIME OUTDIR"""
import sys, os, math
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
case, tm, out = sys.argv[1:4]
D = os.path.join(case, "postProcessing", "cuts", tm); RHO = 0.366
os.makedirs(out, exist_ok=True)
Y_M = 0.215 + 6.079 / 2
AX = {1: np.array([0.0, 0.0]), 2: np.array([0.0, 2 * Y_M])}
NM = {1: "HC", 2: "RC"}
VF = {1: np.array([-0.10, 0.215]), 2: np.array([-0.10, 2 * Y_M - 0.215])}
def load(n):
    a = np.loadtxt(os.path.join(D, n + ".xy")); return a[:, :3], a[:, 3:6], a[:, 6] * RHO
def tri(x, y, lmax=0.45):
    t = mtri.Triangulation(x, y); p = np.stack([x[t.triangles], y[t.triangles]], -1)
    e = np.max([np.hypot(*(p[:, i] - p[:, (i + 1) % 3]).T) for i in range(3)], 0); t.set_mask(e > lmax); return t
def vtheta(P, U):
    # around the nearest cyclone axis; + = counter-clockwise from above
    c = np.where((np.hypot(*(P[:, :2] - AX[1]).T) < np.hypot(*(P[:, :2] - AX[2]).T))[:, None], AX[1], AX[2])
    r = P[:, :2] - c; R = np.maximum(np.hypot(*r.T), 1e-6)
    return (r[:, 0] * U[:, 1] - r[:, 1] * U[:, 0]) / R, R
FIELDS = [("speed |U|, m/s", lambda P, U, p: np.linalg.norm(U, axis=1), np.linspace(0, 65, 27), "turbo"),
          ("v_theta, m/s (+ CCW from above)", lambda P, U, p: vtheta(P, U)[0], np.linspace(-80, 80, 33), "RdBu_r"),
          ("U_z, m/s (+ up)", lambda P, U, p: U[:, 2], np.linspace(-40, 40, 33), "RdBu_r"),
          ("static p, Pa (vs outlet total p)", lambda P, U, p: p, np.linspace(-1500, 2000, 36), "viridis")]
def vertical(name, hcol, sign, xlab, title, xlim=None):
    P, U, p = load(name); h = sign * P[:, hcol]; t = tri(h, P[:, 2])
    fig, axs = plt.subplots(2, 2, figsize=(15, 12), dpi=110)
    for ax, (lab, f, lev, cm) in zip(axs.flat, FIELDS):
        cs = ax.tricontourf(t, f(P, U, p), levels=lev, cmap=cm, extend="both")
        fig.colorbar(cs, ax=ax, shrink=0.8, label=lab); ax.set_aspect("equal"); ax.set_title(lab)
        ax.set_xlabel(xlab); ax.set_ylabel("z, m")
        if xlim: ax.set_xlim(*xlim)
    fig.suptitle(title); fig.tight_layout(); fig.savefig(os.path.join(out, f"vert_{name}.png"), bbox_inches="tight"); plt.close(fig)
vertical("x0", 1, -1, "east, m (RC left, HC right)", "Vertical cut through both cyclone axes (x = 0), looking north")
vertical("yc1", 0, 1, "north, m (furnace right)", "Vertical cut through HC (cyclone 1) axis (y = 0), looking west", xlim=(-8, 13))
vertical("yc2", 0, 1, "north, m (furnace right)", "Vertical cut through RC (cyclone 2) axis (y = 6.51), looking west", xlim=(-8, 13))
# horizontal cuts: speed and U_z
for n in ["z47", "z50", "z53", "z55", "z57", "z60"]:
    P, U, p = load(n); X, Y = -P[:, 1], P[:, 0]; t = tri(X, Y)
    fig, axs = plt.subplots(1, 2, figsize=(15, 7), dpi=110)
    for ax, (lab, f, lev, cm) in zip(axs, [FIELDS[0], FIELDS[2]]):
        cs = ax.tricontourf(t, f(P, U, p), levels=lev, cmap=cm, extend="both"); fig.colorbar(cs, ax=ax, shrink=0.8, label=lab)
        ax.set_aspect("equal"); ax.set_title(lab); ax.set_xlabel("east, m"); ax.set_ylabel("north, m")
    k = slice(None, None, max(1, len(X) // 500)); axs[0].quiver(X[k], Y[k], -U[k, 1], U[k, 0], color="k", scale=2500, width=0.002)
    fig.suptitle(f"Horizontal cut z = {P[0, 2]:.1f} m, plan, north up"); fig.tight_layout()
    fig.savefig(os.path.join(out, f"plan2_{n}.png"), bbox_inches="tight"); plt.close(fig)
# numbers
L = []
def area_mean(P, f, sel, a=0, b=1):
    t = tri(P[:, a], P[:, b]); tr = t.triangles[~t.mask]; xa, ya = P[tr, a], P[tr, b]
    A = 0.5 * np.abs((xa[:, 1] - xa[:, 0]) * (ya[:, 2] - ya[:, 0]) - (xa[:, 2] - xa[:, 0]) * (ya[:, 1] - ya[:, 0]))
    fm = f[tr].mean(1); s = sel(xa.mean(1), ya.mean(1)); return np.sum(A[s] * fm[s]) / A[s].sum(), A[s].sum()
P, U, p = load("z47"); pf, _ = area_mean(P, p, lambda x, y: np.hypot(x - 9.15, y - Y_M) < 3.35); L.append(f"furnace z 47.5: mean static p {pf:.0f} Pa")
for c in (1, 2):
    for n in ["z50", "z53", "z55"]:
        P, U, p = load(n); vt, R = vtheta(P, U)
        m = np.hypot(*(P[:, :2] - AX[c]).T) < 2.5
        L.append(f"{NM[c]} z {P[0, 2]:.1f}: p at axis {p[m][np.argmin(R[m])]:.0f} Pa, near wall {np.mean(p[m & (R > 2.2)]):.0f} Pa, "
                 f"max |v_theta| {np.abs(vt[m]).max():.0f} m/s, max U_z up {U[m, 2].max():.0f} / down {U[m, 2].min():.0f} m/s")
    P, U, p = load("z57"); sel = lambda x, y, c=c: np.hypot(x - VF[c][0], y - VF[c][1]) < 1.09
    pm, _ = area_mean(P, p, sel); uzm, A = area_mean(P, U[:, 2], sel)
    vt, R = vtheta(P - np.r_[VF[c] - AX[c], 0], U); m = np.hypot(*(P[:, :2] - VF[c]).T) < 1.09
    L.append(f"{NM[c]} outlet pipe z 57.3: mean p {pm:.0f} Pa, mean U_z {uzm:.1f} m/s, max |v_theta| {np.abs(vt[m]).max():.0f} m/s, "
             f"reverse (down) flow {np.mean(U[m, 2] < 0) * 100:.0f} % of points")
P, U, p = load("z60"); pc, _ = area_mean(P, p, lambda x, y: x < -3.0); L.append(f"merge chamber z 60 (x < -3): mean p {pc:.0f} Pa")
P, U, p = load("outlet"); L.append(f"WHB inlet section: mean static p {p.mean():.0f} Pa")
open(os.path.join(out, "summary2.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
