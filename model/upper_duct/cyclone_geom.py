"""Gas volume (inner geometry) of cyclone 1, from the drawings of 11.12.2026 (docs/runs/upper_duct/drawings).

Frame: origin on the cyclone axis, x = plant north (right on the plan sheet), y = west (up on the plan sheet),
z = absolute elevation, m. Dimensions marked EST are scaled from the sheets or assumed; see PLAN.md.
Writes STL files (gas, vortex finder wall, ramp) and an interactive HTML view.
"""
import math, sys, os
import numpy as np
import manifold3d as m3
import trimesh

OUT = sys.argv[1] if len(sys.argv) > 1 else "."
SEG = 160

R = 2.5                      # body ID 5000
Z_CONE0, Z_CYL0 = 49.545 - 7.464, 49.545   # 30 deg cone R 2.5 -> 0.5 over 7.464
Z_DIP0 = 41.745              # dipleg ID 1000 bottom
Z_ROOF = 56.379 - 0.200      # roof steel 56.379 minus lining 200 (EST)
VF_RI, VF_T = 1.075, 0.03    # vortex finder ID 2150 (EST: = outlet pipe 2848 - 2x350 lining), wall (EST)
VF_Z0 = 53.525
VF_OFF = (-0.10, 0.215)      # EST from the plan sheet: ~0.24 m, mostly west
Z_TOP = 61.900 + 0.613       # inner top of the outlet pipe
OUT_Z0, OUT_Z1 = 58.100, 61.900   # side outlet window, 3800
OUT_W = 2.148 - 2 * 0.350    # EST inner width (2148 outer, lining 350)
OUT_L = 1.9                  # duct end from the pipe axis (EST reading of 1900)
OUT_DIR = math.radians(135)  # EST: as drawn on detail L2 (up-left), assuming that sheet also has north to the right
IN_Z0, IN_Z1 = 51.98, Z_ROOF  # EST inlet window height (detail L, stiffeners 52.646..55.646)
IN_ANG = math.radians(25.1)  # outer inlet wall direction on the plan (scaled), tangent to the body
IN_L = 5.42                  # outer wall length from the tangent point to the flange
IN_TAPER = math.radians(14)
RAMP_L = 3.711
RAMP = [(0.0, 0.318), (0.271, 0.554), (1.233, 0.554), (2.057, 0.126), (2.073, 0.126)]  # section E-E: (across, depth)

d = np.array([math.cos(IN_ANG), math.sin(IN_ANG)])
nin = np.array([-d[1], d[0]])          # across the inlet, towards the sharp edge
T = -R * nin                           # tangent point of the outer inlet wall
def uv(u, v):
    p = T + u * d + v * nin
    return [float(p[0]), float(p[1])]
# sharp edge: where the inner wall meets the body circle; inner wall at 14 deg to the outer wall
# solve |T + u d + v nin| = R with v = 1.43 measured on the sheet -> use the sheet value
V_EDGE = 1.43
U_EDGE = math.sqrt(R**2 - (V_EDGE - R)**2)
V_FL = V_EDGE + (IN_L - U_EDGE) * math.tan(IN_TAPER)

def prism(poly, z0, z1):
    a = np.array(poly)
    if 0.5 * np.sum(a[:, 0] * np.roll(a[:, 1], -1) - np.roll(a[:, 0], -1) * a[:, 1]) < 0:
        poly = poly[::-1]
    return m3.Manifold.extrude(m3.CrossSection([poly]), z1 - z0).translate((0, 0, z0))

def cyl(r0, r1, z0, z1, off=(0, 0)):
    return m3.Manifold.cylinder(z1 - z0, r0, r1, SEG).translate((off[0], off[1], z0))

body = cyl(R, R, Z_CYL0, Z_ROOF) + cyl(0.5, R, Z_CONE0, Z_CYL0) + cyl(0.5, 0.5, Z_DIP0, Z_CONE0 + 0.001)
inlet = prism([uv(0, 0), uv(IN_L, 0), uv(IN_L, V_FL), uv(U_EDGE, V_EDGE), uv(0, V_EDGE)], IN_Z0, IN_Z1)
pipe = cyl(VF_RI, VF_RI, Z_ROOF - 0.001, Z_TOP, VF_OFF)
od = np.array([math.cos(OUT_DIR), math.sin(OUT_DIR)]); on = np.array([-od[1], od[0]])
c = np.array(VF_OFF)
outd = prism([list(c + s * od + t * on) for s, t in
              [(0, -OUT_W / 2), (OUT_L, -OUT_W / 2), (OUT_L, OUT_W / 2), (0, OUT_W / 2)]], OUT_Z0, OUT_Z1)
vf = cyl(VF_RI + VF_T, VF_RI + VF_T, VF_Z0, Z_ROOF + 0.001, VF_OFF) - cyl(VF_RI, VF_RI, VF_Z0 - 0.01, Z_ROOF + 0.01, VF_OFF)

# ramp: oblique truncated pyramid hanging from the roof at the inner corner where the inlet meets the body
# (user 11.12; roof plan sketch + section E-E). Base 2.073 across x RAMP_L along the inner inlet wall, its long
# edge on the inner wall line (extended into the body), placed around the sharp edge: RAMP_S0..RAMP_S1 along
# the wall from the edge (EST from the roof plan sketch). Flat bottom 0.554 below the roof, shifted across
# as in E-E: inset 0.840 (27 deg) at the inner wall side, 0.271 (41 deg) at the outer side (EST: which side).
# Along the wall the bottom insets are not dimensioned: EST 0.55 at each end. Clipped by the gas volume.
RAMP_W, RAMP_D = 2.073, 0.554
RAMP_S0, RAMP_S1 = -1.10, 0.95
RAMP_IN_T = (0.840, 0.271)             # inner wall side, outer side
RAMP_END_IN = 0.55
a2 = IN_ANG + IN_TAPER
d2 = np.array([math.cos(a2), math.sin(a2)])
n2 = -np.array([-d2[1], d2[0]])        # from the inner wall towards the outer wall
C = np.array(uv(U_EDGE, V_EDGE))
def P(s_, t_, z):
    q = C + s_ * d2 + t_ * n2
    return (float(q[0]), float(q[1]), z)
zc = IN_Z1 + 0.05
pts = [P(s_, t_, zc) for s_ in (RAMP_S0, RAMP_S1) for t_ in (0, RAMP_W)]
pts += [P(s_, t_, IN_Z1 - RAMP_D) for s_ in (RAMP_S0 + RAMP_END_IN, RAMP_S1 - RAMP_END_IN)
        for t_ in (RAMP_IN_T[0], RAMP_W - RAMP_IN_T[1])]
ramp = m3.Manifold.hull_points(pts) ^ (body + inlet)

gas = body + inlet + pipe + outd - vf - ramp

def tm(m):
    g = m.to_mesh()
    return trimesh.Trimesh(np.array(g.vert_properties)[:, :3], np.array(g.tri_verts))
os.makedirs(OUT, exist_ok=True)
G, V, Rm = tm(gas), tm(vf), tm(ramp)
for name, t in [("cyclone1_gas", G), ("cyclone1_vortex_finder", V), ("cyclone1_ramp", Rm)]:
    t.export(os.path.join(OUT, name + ".stl"))
print(f"gas volume {G.volume:.1f} m3, watertight {G.is_watertight}; inlet width at edge {V_EDGE:.2f}, "
      f"at flange {V_FL:.2f}; inlet area {V_EDGE*(IN_Z1-IN_Z0):.2f} m2; ramp volume {Rm.volume:.2f} m3")

import plotly.graph_objects as go
def mesh(t, color, op, name):
    v, f = t.vertices, t.faces
    return go.Mesh3d(x=v[:, 0], y=v[:, 1], z=v[:, 2], i=f[:, 0], j=f[:, 1], k=f[:, 2], color=color,
                     opacity=op, name=name, showlegend=True, flatshading=True,
                     lighting=dict(ambient=0.55, diffuse=0.8, specular=0.1))
fig = go.Figure([mesh(G, "#4a90d9", 0.28, "gas volume"), mesh(V, "#d9534f", 1.0, "vortex finder"),
                 mesh(Rm, "#f0ad4e", 1.0, "inlet ramp")])
fig.update_layout(scene=dict(aspectmode="data", xaxis_title="x north, m", yaxis_title="y west, m",
                             zaxis_title="z, m"), margin=dict(l=0, r=0, t=30, b=0),
                  title="Cyclone 1, gas volume (inner geometry), draft 11.12.2026")
fig.write_html(os.path.join(OUT, "cyclone1_3d.html"), include_plotlyjs=True)
