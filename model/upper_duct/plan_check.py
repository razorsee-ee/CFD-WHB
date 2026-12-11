"""Plan view (from above) of cyclone 1 inlet corner with the ramp, to compare with the user's sketch."""
import runpy, sys, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
out = sys.argv[1]
sys.argv = ["x", "/tmp/_cyc_tmp"]
g = runpy.run_path(os.path.join(os.path.dirname(__file__), "cyclone_geom.py"))
fig, ax = plt.subplots(figsize=(9, 7), dpi=160)
th = np.linspace(0, 2 * np.pi, 400)
ax.plot(g["R"] * np.cos(th), g["R"] * np.sin(th), "k-", lw=1.2, label="body ID 5000")
o = g["VF_OFF"]; r = g["VF_RI"]
ax.plot(o[0] + r * np.cos(th), o[1] + r * np.sin(th), "r-", lw=1, label="vortex finder")
uv = g["uv"]
for a, b in [((0, 0), (g["IN_L"], 0)), ((g["U_EDGE"], g["V_EDGE"]), (g["IN_L"], g["V_FL"]))]:
    p, q = uv(*a), uv(*b); ax.plot([p[0], q[0]], [p[1], q[1]], "k-", lw=1.2)
pts = np.array(g["pts"])
top = pts[[0, 1, 3, 2, 0]]; bot = pts[[8, 9, 11, 10, 8]]
ax.plot(top[:, 0], top[:, 1], "-", color="#8a5a00", lw=2, label="ramp steel, base on roof")
ax.plot(bot[:, 0], bot[:, 1], "-", color="#d9822b", lw=1.5, label="ramp flat bottom (554)")
for i, j in [(0, 8), (2, 10), (1, 9), (3, 11)]:
    ax.plot([pts[i, 0], pts[j, 0]], [pts[i, 1], pts[j, 1]], "-", color="#d9822b", lw=0.8)
# user's sketch over the plan (scaled 10 mm/px from the body circle): visible outline of the ramp
u = np.array([(1.40, 1.08), (2.28, 1.62), (2.50, 1.38), (2.65, 0.80), (2.95, 0.75), (3.65, 1.25), (4.20, 0.28),
              (2.45, -0.70), (1.40, 1.08)])
ax.plot(u[:, 0], u[:, 1], "--", color="red", lw=1.2, label="user's sketch (scaled)")
ax.plot(0, 0, "k+")
ax.set_aspect("equal"); ax.grid(alpha=0.3); ax.set_xlim(-3, 6.5); ax.set_ylim(-3, 3)
ax.set_xlabel("x north, m"); ax.set_ylabel("y west, m"); ax.legend(loc="lower left", fontsize=8)
ax.set_title("Cyclone 1 inlet corner, plan from above (gas-side walls)")
fig.savefig(out, bbox_inches="tight")
