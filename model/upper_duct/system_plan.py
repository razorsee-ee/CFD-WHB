"""Plan of the whole upper system from cyclone 1 geometry + furnace data, for checking with the user.
Inlet duct: outer wall straight, inner wall at the taper; furnace window 2270 wide (gas) where the inlet
width reaches 2270. Furnace ID 6.7, round. Cyclone 2 = mirror of cyclone 1 about the plane through the furnace
centre between the two windows (pillar between windows EST from the inside view)."""
import runpy, sys, os, math
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
out = sys.argv[1]; sys.argv = ["x", "/tmp/_cyc_tmp"]
g = runpy.run_path(os.path.join(os.path.dirname(__file__), "cyclone_geom.py"))
uv, d, d_in, nin = g["uv"], g["d"], g["d_in"], g["nin"]
U_E, V_E, TAP = g["U_EDGE"], g["V_EDGE"], g["IN_TAPER"]
W_WIN, R_F, PILLAR = 2.27, 3.35, float(os.environ.get("PILLAR", 1.05))   # pillar: fitted to outlet axes 6.1 m apart (user)
du = (W_WIN - V_E) / math.tan(TAP)                 # along the outer wall from the edge to the furnace window
P_out = np.array(uv(U_E + du, 0)); P_in = np.array(uv(U_E, V_E)) + du / math.cos(TAP) * d_in
W = (P_out + P_in) / 2
ax = (P_in - P_out); ax = np.array([ax[1], -ax[0]]) / np.linalg.norm(ax)   # normal to the window chord
if ax @ (W - 0) < 0: ax = -ax                       # pointing away from the cyclone
F = W + math.sqrt(R_F**2 - (W_WIN / 2)**2) * ax     # furnace centre
# cyclone 2 window: next to cyclone 1 window (side chosen by SIDE), chord centres (W_WIN + PILLAR) apart
ang = 2 * math.asin((W_WIN + PILLAR) / 2 / R_F)
_a, _b = W - F, P_out - W
side = np.sign(_a[0] * _b[1] - _a[1] * _b[0])          # rotate towards the outer wall
def rot(p, c, a):
    ca, sa = math.cos(a), math.sin(a); q = p - c
    return c + np.array([ca * q[0] - sa * q[1], sa * q[0] + ca * q[1]])
side = side * float(os.environ.get("SIDE", -1))   # -1: sharp-edge (inner) walls face each other, as in the 3D screenshot
a2 = side * ang
mid = rot(W, F, a2 / 2)                             # mirror line: through F and the pillar centre
m = (mid - F) / np.linalg.norm(mid - F)
def mirror(p):
    q = p - F; return F + 2 * (q @ m) * m - q
C2 = mirror(np.zeros(2))
inner_len = du / math.cos(TAP)
vf1 = np.array(g["VF_OFF"]); vf_dist = float(np.linalg.norm(mirror(vf1) - vf1))
print(f"inlet length along the outer wall edge->window {du:.2f} m, inner wall {inner_len:.2f} m (gas side)")
print(f"inner wall steel length ~ {inner_len - 0.6:.2f} m (minus 2 x 0.3 lining; user: 3.2 m by the 3D model)")
print(f"furnace centre ({F[0]:.2f}, {F[1]:.2f}); cyclone 2 axis ({C2[0]:.2f}, {C2[1]:.2f}); "
      f"cyclone axes {np.linalg.norm(C2):.2f} m apart, outlet pipe axes {vf_dist:.2f} m; windows {math.degrees(ang):.1f} deg apart on the furnace")
fig, axp = plt.subplots(figsize=(9, 8), dpi=150)
th = np.linspace(0, 2 * np.pi, 300)
def pl(xs, ys, *a, **kw):   # drawn with the furnace up, as in the 3D top views: right = -y (east), up = x (north)
    axp.plot(-np.asarray(ys), np.asarray(xs), *a, **kw)
def poly(pts, **kw):
    pts = np.array(pts + [pts[0]]); pl(pts[:, 0], pts[:, 1], **kw)
for k, tr in enumerate([lambda p: np.array(p), mirror]):
    c = tr(np.zeros(2)); pl(c[0] + 2.5 * np.cos(th), c[1] + 2.5 * np.sin(th), "k-")
    vf = tr(np.array(g["VF_OFF"])); pl(vf[0] + 1.075 * np.cos(th), vf[1] + 1.075 * np.sin(th), "r-", lw=0.8)
    inlet = [uv(0, 0), list(P_out), list(P_in), uv(U_E, V_E), uv(0, V_E)]
    poly([list(tr(np.array(p))) for p in inlet], color="tab:blue")
    od, on, c0 = g["od"], g["on"], g["c"]
    if k == 0:
        L1 = float(os.environ.get("BOX1_L", 4.6))   # cyclone 1 box extended until it enters the merge chamber
        box = [c0 + s * od + t * on for s, t in [(0, -0.724), (L1, -0.724), (L1, 0.724), (0, 0.724)]]
    else:   # cyclone 2 box: normal to the line between outlet axes, away from the furnace (3D top view);
        vf1 = np.array(g["VF_OFF"]); vf2 = mirror(vf1); v = (vf2 - vf1) / np.linalg.norm(vf2 - vf1)
        od2 = np.array([-v[1], v[0]]); od2 = -od2 if od2 @ (F - vf2) > 0 else od2
        on2 = np.array([-od2[1], od2[0]]); sh = -on2 * g["OUT_SHIFT"]   # tangential side mirrored (EST)
        box = [vf2 + sh + s * od2 + t * on2 for s, t in [(0, -0.724), (3.4, -0.724), (3.4, 0.724), (0, 0.724)]]
        # merge chamber (3D top view, 7 mm/px): gas width 4.666, centred 0.92 m from the cyclone-2 outlet axis
        # towards cyclone 1, starts ~3.0 m from the line between outlet axes, ~4 m long to the bend (side view)
        cc = vf2 - 0.92 * v
        ch = [cc + s * od2 + t * v for s, t in [(3.0, -2.333), (7.0, -2.333), (7.0, 2.333), (3.0, 2.333)]]
        poly([list(p) for p in ch], color="tab:purple", label="merge chamber (start of inclined duct)")
        box = [mirror(p) for p in box]   # undone by tr below
    poly([list(tr(np.array(p))) for p in box], color="tab:green")
    axp.text(-c[1] + 0.2, c[0] + 0.2, f"cyclone {k + 1}", fontsize=9)
pl(F[0] + R_F * np.cos(th), F[1] + R_F * np.sin(th), "-", color="tab:orange", label="furnace ID 6.7")
pl([F[0], mid[0]], [F[1], mid[1]], ":", color="gray")
axp.set_aspect("equal"); axp.grid(alpha=0.3)
axp.set_xlabel("east (-y), m"); axp.set_ylabel("north (x), m")
axp.set_title("Upper system, plan from above (gas-side walls), draft: check against the 3D model")
axp.legend(loc="lower right", fontsize=8)
fig.savefig(out, bbox_inches="tight")
