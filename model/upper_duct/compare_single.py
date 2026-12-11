"""Compare the stand-alone HC cyclone run with HC inside the full upper-system run:
azimuthally averaged v_theta(r) and U_z(r) at several heights, and the vortex-centre offset.
Usage: python3 -I compare_single.py SINGLE.vtk FULL.vtk OUTDIR [SINGLE2.vtk ...]  (extra singles are averaged in)"""
import sys, os
import numpy as np
import pyvista as pv
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
single, full, out = sys.argv[1:4]; extra = sys.argv[4:]
os.makedirs(out, exist_ok=True)
ZS = [47.0, 50.0, 53.0, 55.0]; RMAX = 3.0
rr = np.linspace(0.05, 2.95, 30); th = np.linspace(0, 2 * np.pi, 72, endpoint=False)
R, TH = np.meshgrid(rr, th, indexing="ij")
def profile(mesh, z):
    pts = np.c_[(R * np.cos(TH)).ravel(), (R * np.sin(TH)).ravel(), np.full(R.size, z)]
    s = pv.PolyData(pts).sample(mesh); U = s.point_data["U"]; ok = s.point_data["vtkValidPointMask"].astype(bool)
    x, y = pts[:, 0], pts[:, 1]; r = np.maximum(np.hypot(x, y), 1e-6)
    vt = (x * U[:, 1] - y * U[:, 0]) / r
    vt = np.where(ok, vt, np.nan).reshape(R.shape); uz = np.where(ok, U[:, 2], np.nan).reshape(R.shape)
    p = np.where(ok, s.point_data["p"], np.nan).reshape(R.shape)
    # vortex centre = minimum of pressure
    i = np.nanargmin(p); xc, yc = pts[i, :2]
    return np.nanmean(vt, 1), np.nanmean(uz, 1), np.hypot(xc, yc)
def load(f):
    m = pv.read(f); return m.cell_data_to_point_data() if "U" not in m.point_data else m
ms = [load(f) for f in [single] + extra]; mf = load(full)
fig, axs = plt.subplots(2, len(ZS), figsize=(4.2 * len(ZS), 8), dpi=110, sharey="row")
L = []
for j, z in enumerate(ZS):
    ps = [profile(m, z) for m in ms]; vs = np.nanmean([p[0] for p in ps], 0); us = np.nanmean([p[1] for p in ps], 0)
    vf, uf, of = profile(mf, z)
    axs[0, j].plot(rr, vs, "C0", lw=2, label="stand-alone HC"); axs[0, j].plot(rr, vf, "C1--", lw=2, label="HC in full system")
    axs[1, j].plot(rr, us, "C0", lw=2); axs[1, j].plot(rr, uf, "C1--", lw=2)
    axs[0, j].set_title(f"z = {z:.0f} m"); axs[1, j].set_xlabel("r from HC axis, m")
    for a in axs[:, j]: a.grid(alpha=0.3); a.axhline(0, color="k", lw=0.5)
    k = (rr > 1.0) & (rr < 2.3)
    L.append(f"z {z:.0f}: v_theta max single {np.nanmax(np.abs(vs)):.1f} / full {np.nanmax(np.abs(vf)):.1f} m/s; "
             f"mean r 1.0-2.3 single {np.nanmean(vs[k]):.1f} / full {np.nanmean(vf[k]):.1f}; "
             f"vortex centre offset single {ps[0][2]:.2f} / full {of:.2f} m")
axs[0, 0].set_ylabel("v_theta (azimuthal mean), m/s"); axs[1, 0].set_ylabel("U_z (azimuthal mean), m/s, + up")
axs[0, 0].legend(); fig.suptitle("HC cyclone: stand-alone model vs inside the full upper system")
fig.tight_layout(); fig.savefig(os.path.join(out, "compare_vtheta_uz.png"), bbox_inches="tight")
open(os.path.join(out, "compare.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
