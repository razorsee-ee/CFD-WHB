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
LINING = 0.300               # refractory everywhere (user 11.12), incl. the ramp
Z_ROOF_STEEL = 56.379
Z_ROOF = Z_ROOF_STEEL - LINING
VF_RI, VF_T = 1.100, float(os.environ.get("VF_T", 0.15))   # outlet pipe ID 2200 (section A-A); vortex finder = bare metal pipe, same ID (user 11.12); wall 0.15 = 2 cells at 0.075 (real ~0.02)
VF_Z0 = 53.525
VF_OFF = (-0.10, 0.215)      # EST from the plan sheet: ~0.24 m, mostly west
Z_TOP = 61.900 + 0.613       # inner top of the outlet pipe
OUT_Z0, OUT_Z1 = 58.100, 61.900   # side outlet window, 3800
OUT_W = 2.148 - 2 * 0.350    # EST inner width (2148 outer, lining 350)
OUT_L = 1.9                  # duct end from the pipe axis (EST reading of 1900)
OUT_DIR = math.radians(135.0)  # detail L2: 135 deg; the 3D top view shows the stub at 45 deg to the line between outlet axes (audit 11.12)
IN_Z0, IN_Z1 = 51.98, Z_ROOF  # EST inlet window height (detail L, stiffeners 52.646..55.646)
IN_ANG = math.radians(25.47) # outer inlet wall direction on the plan (circle-fit check 11.12), tangent to the body
IN_AX = math.radians(32.45)  # inlet axis; 5420 is measured from the cyclone axis along it to the flange face
IN_L = 5.42                  # flange face: perpendicular to the inlet axis at this station
IN_TAPER = math.radians(13.95)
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
V_EDGE = 1.38                # inlet width at the sharp edge, normal to the outer wall (check 11.12)
U_EDGE = math.sqrt(R**2 - (V_EDGE - R)**2)
ax_ = np.array([math.cos(IN_AX), math.sin(IN_AX)])
def at_flange(p0, dirv):      # where a wall line from p0 along dirv meets the flange face
    p0 = np.array(p0); return list(p0 + (IN_L - p0 @ ax_) / (dirv @ ax_) * dirv)
d_in = np.array([math.cos(IN_ANG + IN_TAPER), math.sin(IN_ANG + IN_TAPER)])
FL_OUT = at_flange(uv(0, 0), d)
FL_IN = at_flange(uv(U_EDGE, V_EDGE), d_in)
V_FL = float(np.linalg.norm(np.array(FL_IN) - np.array(FL_OUT)))

def prism(poly, z0, z1):
    a = np.array(poly)
    if 0.5 * np.sum(a[:, 0] * np.roll(a[:, 1], -1) - np.roll(a[:, 0], -1) * a[:, 1]) < 0:
        poly = poly[::-1]
    return m3.Manifold.extrude(m3.CrossSection([poly]), z1 - z0).translate((0, 0, z0))

def cyl(r0, r1, z0, z1, off=(0, 0)):
    return m3.Manifold.cylinder(z1 - z0, r0, r1, SEG).translate((off[0], off[1], z0))

body = cyl(R, R, Z_CYL0, Z_ROOF) + cyl(0.5, R, Z_CONE0, Z_CYL0) + cyl(0.5, 0.5, Z_DIP0, Z_CONE0 + 0.001)
inlet = prism([uv(0, 0), FL_OUT, FL_IN, uv(U_EDGE, V_EDGE), uv(0, V_EDGE)], IN_Z0, IN_Z1)
pipe = cyl(VF_RI, VF_RI, Z_ROOF - 0.001, Z_TOP, VF_OFF)
od = np.array([math.cos(OUT_DIR), math.sin(OUT_DIR)]); on = np.array([-od[1], od[0]])
OUT_SHIFT = 0.33              # L2: centreline ~350 off the pipe axis; 0.33 so the wall cuts the pipe cleanly (no 1 mm cusp)
c = np.array(VF_OFF) + OUT_SHIFT * on   # towards 225 deg for OUT_DIR 135
outd = prism([list(c + s * od + t * on) for s, t in
              [(0, -OUT_W / 2), (OUT_L, -OUT_W / 2), (OUT_L, OUT_W / 2), (0, OUT_W / 2)]], OUT_Z0, OUT_Z1)
vf = cyl(VF_RI + VF_T, VF_RI + VF_T, VF_Z0, Z_ROOF + 0.001, VF_OFF) - cyl(VF_RI, VF_RI, VF_Z0 - 0.01, Z_ROOF + 0.01, VF_OFF)

# ramp: steel box hanging from the roof at the inner corner of the inlet/body junction (user 11.12),
# section E-E: vertical skirts 318 (outer side) / 126 (inner side), then sloped faces (41 / 27 deg) to a flat
# bottom 554 below the roof steel, bottom 0.271..1.233 across the 2.073 width. Placement: the user's own
# sketch over the plan (drawings/cyclone1_ramp_on_plan_by_user.png, scaled 10 mm/px from the body circle):
# base centre RAMP_C, long edges at RAMP_ANG, length 2.0; flat bottom ~0.87 long, insets 0.30 at the
# cyclone end and 0.85 at the far end (all scaled from that sketch, consistent with 3711 / 1812.5).
RAMP_W, RAMP_D = 2.073, 0.554
RAMP_C, RAMP_ANG, RAMP_LEN = (2.80, 0.68), math.radians(29.2), 2.5   # length: section C-C
RAMP_IN0, RAMP_IN1 = 0.50, 1.20        # bottom insets along (C-C: ~48 deg cyclone end, ~25 deg flange end, flat 0.8)
SK_OUT, SK_IN = 0.318, 0.126
A_OUT, A_IN = 0.271, 2.073 - 1.233     # bottom insets across from the outer / inner long edge
e_l = np.array([math.cos(RAMP_ANG), math.sin(RAMP_ANG)])
tout = np.array([e_l[1], -e_l[0]])     # across, towards the outer inlet wall
def P(s_, t_, dz):
    q = np.array(RAMP_C) + s_ * e_l + t_ * tout
    return (float(q[0]), float(q[1]), Z_ROOF - dz)   # lining is inside the ramp: 554 below the roof gas surface
s0, s1 = -RAMP_LEN / 2, RAMP_LEN / 2
t_o, t_i = RAMP_W / 2, -RAMP_W / 2
pts = [P(s_, t_, 0.0) for s_ in (s0, s1) for t_ in (t_o, t_i)]
pts += [P(s_, t_o, SK_OUT) for s_ in (s0, s1)] + [P(s_, t_i, SK_IN) for s_ in (s0, s1)]
pts += [P(s_, t_, RAMP_D) for s_ in (s0 + RAMP_IN0, s1 - RAMP_IN1) for t_ in (t_o - A_OUT, t_i + A_IN)]
ramp_steel = m3.Manifold.hull_points(pts)
sph = trimesh.creation.icosphere(subdivisions=2, radius=LINING).vertices
ramp_lined = m3.Manifold.hull_points([tuple(np.array(p_) + v) for p_ in pts for v in sph])
ramp = ramp_steel ^ (body + inlet)     # the part that is in the gas (section along the inlet: box refractory-filled)

gas = body + inlet + pipe + outd - vf - ramp

def tm(m):
    g = m.to_mesh()
    return trimesh.Trimesh(np.array(g.vert_properties)[:, :3], np.array(g.tri_verts))
os.makedirs(OUT, exist_ok=True)
G, V, Rm = tm(gas), tm(vf), tm(ramp)
RS = tm(ramp_steel)
for name, t in [("cyclone1_gas", G), ("cyclone1_vortex_finder", V), ("cyclone1_ramp", Rm), ("cyclone1_ramp_steel", RS)]:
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
                 mesh(Rm, "#f0ad4e", 0.55, "ramp (in gas)"),
                 mesh(RS, "#8a5a00", 1.0, "ramp steel")])
fig.update_layout(scene=dict(aspectmode="data", xaxis_title="x north, m", yaxis_title="y west, m",
                             zaxis_title="z, m"), margin=dict(l=0, r=0, t=30, b=0),
                  title="Cyclone 1, gas volume (inner geometry), draft 11.12.2026")
fig.write_html(os.path.join(OUT, "cyclone1_3d.html"), include_plotlyjs=True)
