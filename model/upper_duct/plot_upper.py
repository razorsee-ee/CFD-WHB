"""Plots and numbers from the coarse upper-system run (raw cutPlane samples written by system/cuts).
Usage: python3 -I plot_upper.py CASE TIME OUTDIR"""
import sys, os, math
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
case, tm, out = sys.argv[1:4]
D = os.path.join(case, "postProcessing", "cuts", tm)
RHO = 0.366
os.makedirs(out, exist_ok=True)
def load(n):
    a = np.loadtxt(os.path.join(D, n + ".xy")); return a[:, :3], a[:, 3:6], a[:, 6]
def tri(x, y, lmax):
    t = mtri.Triangulation(x, y)
    p = np.stack([x[t.triangles], y[t.triangles]], -1)
    e = np.max([np.hypot(*(p[:, i] - p[:, (i + 1) % 3]).T) for i in range(3)], 0)
    t.set_mask(e > lmax); return t
def tri_area_avg(t, x, y, f):
    tr = t.triangles[~t.mask]; xa, ya = x[tr], y[tr]
    A = 0.5 * np.abs((xa[:, 1] - xa[:, 0]) * (ya[:, 2] - ya[:, 0]) - (xa[:, 2] - xa[:, 0]) * (ya[:, 1] - ya[:, 0]))
    return A, f[tr].mean(1), xa.mean(1), ya.mean(1)
C1 = np.zeros(2); Y_M = 0.215 + 6.079 / 2; C2 = np.array([0.0, 2 * Y_M]); VF1 = np.array([-0.10, 0.215]); VF2 = np.array([-0.10, 2 * Y_M - 0.215])
lines = []
# plan views (furnace up: right = -y, up = x)
for n, ttl in [("z55", "z = 55.0 (cyclone top, inlets)"), ("z53", "z = 53.0 (below vortex finders)"), ("z60", "z = 60.0 (outlet boxes, merge chamber)")]:
    P, U, p = load(n); sp = np.linalg.norm(U, axis=1)
    X, Y = -P[:, 1], P[:, 0]; t = tri(X, Y, 0.6)
    fig, ax = plt.subplots(figsize=(8, 8), dpi=130)
    cs = ax.tricontourf(t, sp, levels=np.linspace(0, 60, 25), cmap="turbo", extend="max")
    k = slice(None, None, max(1, len(X) // 500)); ax.quiver(X[k], Y[k], -U[k, 1], U[k, 0], color="k", scale=1500, width=0.002)
    fig.colorbar(cs, ax=ax, shrink=0.7, label="|U|, m/s"); ax.set_aspect("equal")
    ax.set_title(f"Speed, {ttl}; plan, north up"); ax.set_xlabel("east, m"); ax.set_ylabel("north, m")
    fig.savefig(os.path.join(out, f"plan_{n}.png"), bbox_inches="tight"); plt.close(fig)
    if n == "z53":   # tangential velocity profiles of both cyclones
        fig, ax = plt.subplots(figsize=(6, 4), dpi=130)
        for c, lab in [(C1, "HC (cyclone 1, east)"), (C2, "RC (cyclone 2, west)")]:
            r = P[:, :2] - c; R = np.hypot(*r.T); m = R < 2.5
            vt = (r[:, 0] * U[:, 1] - r[:, 1] * U[:, 0]) / np.maximum(R, 1e-6)
            bins = np.linspace(0, 2.5, 21); idx = np.digitize(R[m], bins)
            prof = [np.mean(vt[m][idx == i]) if np.any(idx == i) else np.nan for i in range(1, len(bins))]
            ax.plot(0.5 * (bins[1:] + bins[:-1]), prof, "o-", label=lab)
            near = m & (np.abs(R - 1.1) < 0.15); lines.append(f"{lab}: v_theta at r 1.1 (z 53) = {vt[near].mean():+.1f} m/s (+ = counter-clockwise from above)")
        ax.axvline(1.1, color="gray", ls=":"); ax.set_xlabel("r from cyclone axis, m"); ax.set_ylabel("v_theta, m/s (+ CCW from above)")
        ax.legend(); ax.grid(alpha=0.3); ax.set_title("Tangential velocity, z = 53.0 (clean gas)")
        fig.savefig(os.path.join(out, "vtheta_z53.png"), bbox_inches="tight"); plt.close(fig)
# flow split through the outlet pipes (z 57.3)
P, U, p = load("z57"); t = tri(P[:, 0], P[:, 1], 0.6)
A, uz, xc, yc = tri_area_avg(t, P[:, 0], P[:, 1], U[:, 2])
q = [np.sum((A * uz)[np.hypot(xc - c[0], yc - c[1]) < 1.2]) for c in (VF1, VF2)]
lines.append(f"outlet pipes z 57.3: HC {q[0]:.1f} m3/s, RC {q[1]:.1f} m3/s ({q[0] / sum(q) * 100:.0f} / {q[1] / sum(q) * 100:.0f} %)")
# vertical section along the duct (y = 5.4), x horizontal
P, U, p = load("y55"); sp = np.linalg.norm(U, axis=1); t = tri(-P[:, 0], P[:, 2], 0.6)
fig, ax = plt.subplots(figsize=(11, 7), dpi=130)
cs = ax.tricontourf(t, sp, levels=np.linspace(0, 40, 21), cmap="turbo", extend="max")
k = slice(None, None, max(1, len(P) // 600)); ax.quiver(-P[k, 0], P[k, 2], -U[k, 0], U[k, 2], color="k", scale=900, width=0.0015)
fig.colorbar(cs, ax=ax, shrink=0.7, label="|U|, m/s"); ax.set_aspect("equal")
ax.set_xlabel("south, m (from cyclone axes)"); ax.set_ylabel("z, m"); ax.set_title("Speed, vertical section y = 5.4 m (furnace, cyclone 2, merge chamber, inclined duct)")
fig.savefig(os.path.join(out, "section_duct.png"), bbox_inches="tight"); plt.close(fig)
# outlet section (end of the inclined duct): velocity normal to the face
P, U, p = load("outlet"); ang = math.radians(51.0); nrm = np.array([-math.cos(ang), 0, -math.sin(ang)])
un = U @ nrm; e1 = np.array([0, 1.0, 0]); e2 = np.cross(nrm, e1)
a, b = P @ e1, -(P @ e2); b = b - b.min(); t = tri(a, b, 0.6)   # b: 0 at the lower wall, up = upper wall
A, um, _, _ = tri_area_avg(t, a, b, un)
mean = np.sum(A * um) / A.sum(); cov = math.sqrt(np.sum(A * (um - mean) ** 2) / A.sum()) / mean
ut = U - np.outer(un, nrm); ut_rms = math.sqrt(np.mean(np.sum(ut ** 2, 1)))
lines.append(f"WHB inlet section: mean normal U {mean:.1f} m/s, max {un.max():.1f}, min {un.min():.1f}, CoV {cov * 100:.0f} %, rms in-plane (swirl/cross) {ut_rms:.1f} m/s")
fig, ax = plt.subplots(figsize=(7, 6), dpi=130)
cs = ax.tricontourf(t, un, levels=21, cmap="turbo"); k = slice(None, None, 2)
ax.quiver(a[k], b[k], ut[k] @ e1, -(ut[k] @ e2), color="w", scale=250, width=0.004)
fig.colorbar(cs, ax=ax, label="normal U, m/s"); ax.set_aspect("equal")
ax.set_xlabel("across, m (y, west +)"); ax.set_ylabel("from lower wall to upper wall, m"); ax.set_title("WHB inlet section: normal velocity + in-plane arrows")
fig.savefig(os.path.join(out, "whb_inlet.png"), bbox_inches="tight"); plt.close(fig)
pin = np.loadtxt(os.path.join(case, "postProcessing", "pin", "0", "surfaceFieldValue.dat"), comments="#")
lines.append(f"static p furnace cut vs outlet total p: {pin[-200:, 1].mean() * RHO:.0f} Pa (rho {RHO}), last 200 it spread {np.ptp(pin[-200:, 1]) * RHO:.0f} Pa")
open(os.path.join(out, "summary.txt"), "w").write("\n".join(lines) + "\n"); print("\n".join(lines))
