"""Shaft ('vertical path') thermocouple: T along height at the drawing position (x = SHAFT/2, 0.3 m from a side
wall) for both side walls, plus T on the horizontal shaft section at z = 26 m with the probe marked.
python model/shaft_tc_plot.py <out.png> <dcs_T> <case:label> [<case:label> ...]
Env: TC_DEPTH (m from the wall, default 1.2, Ed 16.12), TC_SIDE (left|right looking along the gas flow, default right: Ed 16.12; +41.250 = model z 23.8)."""
import os
import sys, numpy as np, pyvista as pv, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "model"); import geometry as g
out, dcs = sys.argv[1], float(sys.argv[2]); cases = [c.split(":", 1) for c in sys.argv[3:]]
DEP = float(os.environ.get("TC_DEPTH", "1.2")); SG = 1 if os.environ.get("TC_SIDE", "right") == "left" else -1
SIDE = "left" if SG > 0 else "right"
zs = np.arange(16.0, 35.01, 0.5)
fig, ax = plt.subplots(1, 3, figsize=(17, 6.5), gridspec_kw=dict(width_ratios=[1.2, 1, 1]))
meshes = []
for (c, lab), ls in zip(cases, ("-", "--", ":")):
    open(f"{c}/case.foam", "a").close()
    r = pv.OpenFOAMReader(f"{c}/case.foam"); r.set_active_time_value(r.time_values[-1])
    m = r.read()["internalMesh"]; meshes.append((m, lab))
    for s, side, col in ((SG, f"TC ({SIDE} wall, {DEP:g} m in)", "tab:red"),):
        pts = np.array([(g.SHAFT / 2, s * (g.W / 2 - DEP), z) for z in zs])
        T = pv.PolyData(pts).sample(m)["T"] - 273.15
        ax[0].plot(T, zs, ls, color=col, lw=2, label=f"{lab}, {side}")
    pts = np.array([(g.SHAFT / 2, 0, z) for z in zs])
    ax[0].plot(pv.PolyData(pts).sample(m)["T"] - 273.15, zs, ls, color="0.4", lw=1.5, label=f"{lab}, centre")
ax[0].axvline(dcs, color="k", lw=2.5, label=f"DCS 'vertical path' {dcs:.1f}")
ax[0].axhline(23.8, color="c", lw=1.5, ls="--", label="TC elevation +41.250 (z 23.8)")
ax[0].set_xlabel("T, °C"); ax[0].set_ylabel("z, m"); ax[0].grid(alpha=.3); ax[0].legend(fontsize=8)
ax[0].set_title(f"T at the thermocouple (mid-depth, {SIDE} wall, {DEP:g} m in) vs height", fontsize=10)
m, lab = meshes[0]
for k, z in enumerate((23.8, 30.0)):
    sl = m.slice(normal="z", origin=(0, 0, z))
    p = sl.points; T = sl.point_data["T"] - 273.15
    a = ax[1 + k]; tc = a.tricontourf(p[:, 0], p[:, 1], T, levels=np.linspace(690, 750, 25), cmap="inferno", extend="both")
    a.plot(g.SHAFT / 2, SG * (g.W / 2 - DEP), "o", ms=11, mfc="cyan", mec="k")
    a.plot([g.SHAFT / 2] * 2, [SG * g.W / 2, SG * (g.W / 2 - DEP)], "k-", lw=2)
    a.set_aspect("equal"); a.set_title(f"{lab}: shaft section z = {z:.0f} m, T °C\n(cyan = thermocouple)", fontsize=10)
    a.set_xlabel("x, m (towards the boiler)"); a.set_ylabel("y, m (+ = east)")
    plt.colorbar(tc, ax=a, shrink=.8)
fig.tight_layout(); fig.savefig(out, dpi=130); print("done", out)
