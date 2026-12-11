"""Cuts of the stand-alone HC cyclone run: vertical cuts through the axis (speed, v_theta, U_z, p) and plan cuts.
Usage: python3 -I plot_single.py CASE TIME OUTDIR"""
import sys, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
case, tm, out = sys.argv[1:4]
D = os.path.join(case, "postProcessing", "cuts", tm); RHO = 0.366
os.makedirs(out, exist_ok=True)
def load(n):
    a = np.loadtxt(os.path.join(D, n + ".xy")); return a[:, :3], a[:, 3:6], a[:, 6] * RHO
def tri(x, y, lmax=0.45):
    t = mtri.Triangulation(x, y); p = np.stack([x[t.triangles], y[t.triangles]], -1)
    e = np.max([np.hypot(*(p[:, i] - p[:, (i + 1) % 3]).T) for i in range(3)], 0); t.set_mask(e > lmax); return t
def vtheta(P, U):
    r = np.maximum(np.hypot(P[:, 0], P[:, 1]), 1e-6); return (P[:, 0] * U[:, 1] - P[:, 1] * U[:, 0]) / r
FIELDS = [("speed |U|, m/s", lambda P, U, p: np.linalg.norm(U, axis=1), np.linspace(0, 50, 26), "turbo"),
          ("v_theta, m/s (+ CCW from above)", lambda P, U, p: vtheta(P, U), np.linspace(-40, 40, 33), "RdBu_r"),
          ("U_z, m/s (+ up)", lambda P, U, p: U[:, 2], np.linspace(-30, 30, 31), "RdBu_r"),
          ("static p, Pa (vs outlet)", lambda P, U, p: p, np.linspace(-800, 800, 33), "viridis")]
for name, hcol, sign, xlab in [("yc1", 0, 1, "north, m (furnace side right)"), ("x0", 1, -1, "east, m")]:
    P, U, p = load(name); h = sign * P[:, hcol]; t = tri(h, P[:, 2])
    fig, axs = plt.subplots(1, 4, figsize=(22, 9), dpi=110)
    for ax, (lab, f, lev, cm) in zip(axs, FIELDS):
        cs = ax.tricontourf(t, f(P, U, p), levels=lev, cmap=cm, extend="both")
        fig.colorbar(cs, ax=ax, shrink=0.7, label=lab); ax.set_aspect("equal"); ax.set_title(lab); ax.set_xlabel(xlab)
    axs[0].set_ylabel("z, m"); fig.suptitle(f"Stand-alone HC cyclone, vertical cut {name} through the axis")
    fig.tight_layout(); fig.savefig(os.path.join(out, f"single_vert_{name}.png"), bbox_inches="tight"); plt.close(fig)
for n in ["z50", "z53", "z55", "z57"]:
    P, U, p = load(n); m = np.hypot(P[:, 0], P[:, 1]) < 3.2; P, U, p = P[m], U[m], p[m]
    X, Y = -P[:, 1], P[:, 0]; t = tri(X, Y, 0.3)
    fig, axs = plt.subplots(1, 3, figsize=(18, 6), dpi=110)
    for ax, (lab, f, lev, cm) in zip(axs, FIELDS[:3]):
        cs = ax.tricontourf(t, f(P, U, p), levels=lev, cmap=cm, extend="both"); fig.colorbar(cs, ax=ax, shrink=0.8, label=lab)
        ax.set_aspect("equal"); ax.set_title(lab); ax.set_xlabel("east, m"); ax.set_ylabel("north, m")
    k = slice(None, None, max(1, len(X) // 400)); axs[0].quiver(X[k], Y[k], -U[k, 1], U[k, 0], color="k", scale=1200, width=0.002)
    fig.suptitle(f"Stand-alone HC, plan z = {P[0, 2]:.1f} m, north up"); fig.tight_layout()
    fig.savefig(os.path.join(out, f"single_plan_{n}.png"), bbox_inches="tight"); plt.close(fig)
print("ok")
