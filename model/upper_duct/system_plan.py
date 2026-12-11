"""Plan of the whole upper system from cyclone 1 geometry + furnace data, and the plan polygons used by
system_geom.py and overlay_top.py. Frame: cyclone 1 axis at the origin, x = north, y = west.
Layout (audit 11.12 against the 3D top views): the line between the two outlet pipe axes runs along y
(normal to north); cyclone 2 = mirror of cyclone 1 about the line y = Y_M along x, which also holds the
furnace centre F. Furnace windows are where the inlet walls meet the furnace circle (ID 6.7).
Outlets: lined stub 1.9 m from each pipe axis (flange), then wider membrane ducts into the merge chamber;
cyclone 1 branch at 32.5 deg to the line between pipe axes (3D top view), cyclone 2 straight.
Usage: python3 -I system_plan.py OUT.png"""
import runpy, sys, os, math
import numpy as np
out = sys.argv[1] if len(sys.argv) > 1 else "/tmp/system_plan.png"
sys.argv = ["x", "/tmp/_cyc_tmp"]
g = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cyclone_geom.py"))
uv, d, d_in = g["uv"], g["d"], g["d_in"]
U_E, V_E = g["U_EDGE"], g["V_EDGE"]
R_F = 3.35
vf1 = np.array(g["VF_OFF"], float)
Y_M = vf1[1] + 6.079 / 2                       # outlet axes 6.079 m apart (3D top view)
F = np.array([float(os.environ.get("F_X", 9.15)), Y_M])   # furnace centre ~9.2 m north of the pipe line (3D roof edge)
m = np.array([1.0, 0.0])                       # mirror line direction (through F)
def mirror(p):
    p = np.asarray(p, float); return np.array([p[0], 2 * Y_M - p[1]])
vf2 = mirror(vf1)
v = (vf2 - vf1) / np.linalg.norm(vf2 - vf1)    # pipe 1 -> pipe 2 (west)
od2 = np.array([-1.0, 0.0])                    # away from the furnace (south)
on2 = np.array([-od2[1], od2[0]])

def hit_circle(a, dr):
    """first t > 0 where a + t*dr meets the furnace circle"""
    q = a - F; b = q @ dr; c = q @ q - R_F**2; disc = b * b - c
    if disc < 0: raise SystemExit("inlet wall misses the furnace circle")
    return -b - math.sqrt(disc)
A_out, A_in = np.array(uv(0, 0)), np.array(uv(U_E, V_E))
t_out, t_in = hit_circle(A_out, d), hit_circle(A_in, d_in)
P_out, P_in = A_out + t_out * d, A_in + t_in * d_in
def inlet_poly(ext):
    return [list(A_out), list(P_out + ext * d), list(P_in + ext * d_in), list(A_in), uv(0, V_E)]

# outlet ducts (plan polygons, gas side); heights in system_geom.py
HW = g["OUT_W"] / 2
od, on, c0 = g["od"], g["on"], g["c"]
S_FL = 1.9                                      # flange of the lined stubs, from the pipe axis
box1 = [c0 + s * od + t * on for s, t in [(0, -HW), (S_FL, -HW), (S_FL, HW), (0, HW)]]
# cyclone 1 membrane branch (3D top view, metal walls, m, rel. to pipe 1 in (x north, y west)), walls inset 0.03
_nw0, _nw1 = np.array([-0.86, 2.18]), np.array([-2.81, 5.22])
_se0, _se1 = np.array([-2.60, 0.46]), np.array([-4.12, 2.88])
bd = (_nw1 - _nw0) / np.linalg.norm(_nw1 - _nw0); bn = np.array([bd[1], -bd[0]])   # bn: from NW wall towards SE
ext0, ext1 = 0.4, 0.4                            # overlap into the stub / into the chamber
branch1 = [vf1 + p for p in [_nw0 + 0.03 * bn - ext0 * bd, _nw1 + 0.03 * bn + ext1 * bd,
                             _se1 - 0.03 * bn + ext1 * bd, _se0 - 0.03 * bn - ext0 * bd]]
sh2 = -on2 * g["OUT_SHIFT"]
box2 = [vf2 + sh2 + s * od2 + t * on2 for s, t in [(0, -HW), (S_FL, -HW), (S_FL, HW), (0, HW)]]
# merge chamber (3D top view): gas width 4.666, centred 0.92 m from pipe 2 towards pipe 1; from 2.6 m south
# of the pipe line to the top bend at 6.0 m (side view)
CH_S0, CH_TOP_END, CH_HW, CH_C = 2.6, 6.0, 4.666 / 2, 0.92
ccen = vf2 - CH_C * v
chamber = [ccen + s * od2 + t * v for s, t in [(CH_S0, -CH_HW), (CH_TOP_END, -CH_HW), (CH_TOP_END, CH_HW), (CH_S0, CH_HW)]]
# cyclone 2 wide duct after the flange: 3D 1.59 W .. 0.88 E of pipe 2 by metal; west side flush with the chamber
w_w, w_e = CH_HW - CH_C, 0.88 - 0.3
box2w = [vf2 + s * od2 + t * v for s, t in [(S_FL - 0.2, -w_e), (CH_S0 + 0.4, -w_e), (CH_S0 + 0.4, w_w), (S_FL - 0.2, w_w)]]

inner_len = float(np.linalg.norm(P_in - A_in))
chord = float(np.linalg.norm(P_out - mirror(P_out)))
print(f"inlet walls to the furnace: outer {t_out:.2f} m, inner {inner_len:.2f} m gas (~{inner_len - 0.6:.2f} steel; user 3.2)")
print(f"window chord {np.linalg.norm(P_out - P_in):.2f} m; pillar (gas, between inner edges) {np.linalg.norm(P_in - mirror(P_in)):.2f} m")
print(f"furnace centre ({F[0]:.2f}, {F[1]:.2f}); cyclone 2 axis {mirror(np.zeros(2)).round(2)}; outlet axes {np.linalg.norm(vf2 - vf1):.3f} m apart")

if __name__ == "__main__":
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axp = plt.subplots(figsize=(9, 8), dpi=150)
    th = np.linspace(0, 2 * np.pi, 300)
    def pl(xs, ys, *a, **kw):   # furnace up, as in the 3D top views: right = -y (east), up = x (north)
        axp.plot(-np.asarray(ys), np.asarray(xs), *a, **kw)
    def poly(pts, **kw):
        pts = np.array([list(p) for p in pts] + [list(pts[0])]); pl(pts[:, 0], pts[:, 1], **kw)
    for k, tr in enumerate([lambda p: np.asarray(p, float), mirror]):
        c = tr(np.zeros(2)); pl(c[0] + 2.5 * np.cos(th), c[1] + 2.5 * np.sin(th), "k-")
        vf = tr(vf1); pl(vf[0] + 1.075 * np.cos(th), vf[1] + 1.075 * np.sin(th), "r-", lw=0.8)
        poly([tr(p) for p in inlet_poly(0)], color="tab:blue")
        axp.text(-c[1] + 0.2, c[0] + 0.2, f"cyclone {k + 1}", fontsize=9)
    for b in (box1, branch1, box2, box2w):
        poly(b, color="tab:green")
    poly(chamber, color="tab:purple", label="merge chamber (top bend at 6.0 m)")
    pl(F[0] + R_F * np.cos(th), F[1] + R_F * np.sin(th), "-", color="tab:orange", label="furnace ID 6.7")
    pl([F[0], vf1[0] - 7], [Y_M, Y_M], ":", color="gray")
    axp.set_aspect("equal"); axp.grid(alpha=0.3)
    axp.set_xlabel("east (-y), m"); axp.set_ylabel("north (x), m")
    axp.set_title("Upper system, plan from above (gas-side walls), after audit 11.12")
    axp.legend(loc="lower right", fontsize=8)
    fig.savefig(out, bbox_inches="tight")
