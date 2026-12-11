"""Gas volume of the whole upper system: furnace top -> two cyclones -> outlet boxes -> merge chamber ->
inclined duct down to the inlet section of the WHB model. Built on cyclone_geom.py (cyclone 1) and the
layout of system_plan.py; cyclone 2 = mirror of cyclone 1 about the vertical plane through the furnace centre
and the pillar between the windows, with its own inlet height (3485) and outlet box (normal to the line
between the outlet axes). Frame and EST values: docs/runs/upper_duct/PLAN.md.
Usage: python3 -I system_geom.py OUTDIR  -> system_gas.stl, system_3d.html
"""
import runpy, sys, os, math
import numpy as np
import manifold3d as m3
import trimesh
OUT = sys.argv[1] if len(sys.argv) > 1 else "."
here = os.path.dirname(os.path.abspath(__file__))
sys.argv = ["x", "/tmp/_sys_tmp"]
sp = runpy.run_path(os.path.join(here, "system_plan.py"))
g = sp["g"]
F, mline, mirror = sp["F"], sp["m"], sp["mirror"]
prism, cyl, uv = g["prism"], g["cyl"], g["uv"]
d, d_in = g["d"], g["d_in"]
U_E, V_E = g["U_EDGE"], g["V_EDGE"]
R_F, Z_ROOF = 3.35, g["Z_ROOF"]

Z_F0 = 47.0                       # furnace cut (inlet patch), ~5 m below the windows
Z_F1 = 57.453 - 0.300             # furnace roof, gas side (flat; the real roof is a low cone)
IN1_Z0, IN2_Z0 = g["IN_Z0"], Z_ROOF - 3.485   # inlet floors: cyclone 1 (4.1 m), cyclone 2 (section C-C)
EXT = 0.8                          # inlet walls extended into the furnace so the union overlaps

inlet_poly = sp["inlet_poly"]     # walls cut where they meet the furnace circle, + ext into the furnace

# cyclone 1 without its own inlet and outlet box (they differ between the cyclones)
core = g["body"] + g["pipe"] - g["vf"]
def ramp_for(inlet):
    return g["ramp_steel"] ^ (g["body"] + inlet)
inlet1 = prism(inlet_poly(EXT), IN1_Z0, g["IN_Z1"])
inlet2_local = prism(inlet_poly(EXT), IN2_Z0, g["IN_Z1"])    # built in cyclone-1 frame, then mirrored
cyc1 = core + inlet1 - g["vf"] - ramp_for(inlet1)
cyc2_local = core + inlet2_local - g["vf"] - ramp_for(inlet2_local)

# mirror about the vertical plane through F with in-plane direction mline
nrm = np.array([-mline[1], mline[0], 0.0])
def mirror_m(man):
    return man.translate((-F[0], -F[1], 0)).mirror(tuple(nrm)).translate((F[0], F[1], 0))
cyc2 = mirror_m(cyc2_local)

# outlet ducts and merge chamber (plan polygons from system_plan.py)
vf1, vf2, v, od2, on2 = g["VF_OFF"], sp["vf2"], sp["v"], sp["od2"], sp["on2"]
vf1 = np.array(vf1)
OZ0, OZ1 = g["OUT_Z0"], g["OUT_Z1"]          # lined stubs (window 58.1..61.9)
CZ0, CZ1 = 57.7 + 0.3, 62.3 - 0.3            # membrane ducts and chamber, gas side
def pr(pts, z0, z1): return prism([list(p) for p in pts], z0, z1)
box1 = pr(sp["box1"], OZ0, OZ1) + pr(sp["branch1"], CZ0, CZ1)
box2 = pr(sp["box2"], OZ0, OZ1) + pr(sp["box2w"], CZ0, CZ1)

# merge chamber + inclined duct: a 2D profile in the vertical plane along od2 (s, z), extruded across 4.666
CH_S0, CH_TOP_END = sp["CH_S0"], sp["CH_TOP_END"]   # chamber start / top bend (6.0 m, side view), along od2
ANG = math.radians(51.0)           # inclined duct (drawing ~51 deg; WHB model sketch 47)
TN = 3.75                          # duct gas depth normal to its axis: WHB model 3.75 = 3D ~4.35 by metal - 2x0.3 lining
Z_END_TOP = 44.84                  # WHB model inlet: upper wall at +44.84 (INLET_OUTER)
t_ = math.tan(ANG)
def z_top(s): return CZ1 - (s - CH_TOP_END) * t_
off = TN / math.cos(ANG)           # vertical distance between the walls
s_bot0 = CH_TOP_END + (CZ1 - off - CZ0) / t_      # where the lower wall leaves the chamber floor
s_end_top = CH_TOP_END + (CZ1 - Z_END_TOP) / t_
ax2 = np.array([math.cos(ANG), -math.sin(ANG)])   # duct axis in (s, z), going down
nrm2 = np.array([math.sin(ANG), math.cos(ANG)])   # towards the upper wall
p_end_top = np.array([s_end_top, Z_END_TOP]); p_end_bot = p_end_top - TN * nrm2
prof = [(CH_S0, CZ0), (s_bot0, CZ0), tuple(p_end_bot), tuple(p_end_top), (CH_TOP_END, CZ1), (CH_S0, CZ1)]
W2 = sp["CH_HW"]
ccen = sp["ccen"]                  # chamber centre line (plan)
loc = m3.Manifold.extrude(m3.CrossSection([prof]), 2 * W2).translate((0, 0, -W2))   # local (s, z, t)
M = [[od2[0], 0.0, v[0], ccen[0]], [od2[1], 0.0, v[1], ccen[1]], [0.0, 1.0, 0.0, 0.0]]
if loc.volume() <= 0 or loc.is_empty():
    loc = m3.Manifold.extrude(m3.CrossSection([prof[::-1]]), 2 * W2).translate((0, 0, -W2))
# lateral offset of the inclined duct, starting at the top bend (user 11.12: ~6 deg; drawing: 1484 to the WHB inlet)
SHIFT_END = 1.484                  # towards +v (west, to cyclone 2 side) at the outlet section centre
pe0 = (p_end_top + p_end_bot) / 2
a_sh = SHIFT_END / (pe0[0] - CH_TOP_END)
upper, lower = loc.split_by_plane((1.0, 0.0, 0.0), CH_TOP_END)   # (s >= bend, s < bend)
upper = upper.warp(lambda p: (p[0], p[1], p[2] + a_sh * (p[0] - CH_TOP_END)))
loc = lower + upper
duct = loc.transform(M)

furnace = cyl(R_F, R_F, Z_F0, Z_F1, (F[0], F[1]))
gas = furnace + cyc1 + cyc2 + box1 + box2 + duct
# optional air jet: horizontal radial stub on the HC cone, end face = jet inlet patch (env JET="z azimuth_deg")
JET = os.environ.get("JET")
if JET:
    jz, jaz = map(float, JET.split()); ja = math.radians(jaz)
    r_c = 0.5 + 2.0 * (jz - 42.081) / (49.545 - 42.081) if jz < 49.545 else 2.5
    stub = m3.Manifold.cylinder(r_c * 0 + 0.8, 0.075, 0.075, 24).rotate((0, 90, 0))   # along +x, length 0.8
    stub = stub.translate((r_c - 0.4, 0, 0)).rotate((0, 0, jaz)).translate((0, 0, jz))
    gas = gas + stub
    print(f"jet stub at z {jz}, azimuth {jaz} deg, cone radius {r_c:.2f}, end at r {r_c + 0.4:.2f}")

def tm(mn):
    gm = mn.to_mesh(); return trimesh.Trimesh(np.array(gm.vert_properties)[:, :3], np.array(gm.tri_verts))
os.makedirs(OUT, exist_ok=True)
G = tm(gas); G.export(os.path.join(OUT, "system_gas.stl"))
tm(g["vf"] + mirror_m(g["vf"])).export(os.path.join(OUT, "vortex_finders.stl"))   # for mesh refinement
pe = (p_end_top + p_end_bot) / 2
print(f"system gas volume {G.volume:.0f} m3, watertight {G.is_watertight}, {len(G.faces)} faces")
print(f"duct: lower wall leaves the chamber at s {s_bot0:.2f}; outlet section centre s {pe[0]:.2f}, z {pe[1]:.2f}; "
      f"axis length ~{(s_end_top - CH_TOP_END) / math.cos(ANG):.1f} m along the upper wall")
print(f"duct lateral offset {SHIFT_END} m at the outlet, {math.degrees(math.atan(a_sh)):.1f} deg in plan")
print(f"cyclone 2 inlet floor {IN2_Z0:.3f}, cyclone 1 inlet floor {IN1_Z0:.3f}")

import plotly.graph_objects as go
def mesh(t, color, op, name):
    vv, f = t.vertices, t.faces
    return go.Mesh3d(x=vv[:, 0], y=vv[:, 1], z=vv[:, 2], i=f[:, 0], j=f[:, 1], k=f[:, 2], color=color, opacity=op,
                     name=name, showlegend=True, flatshading=True, lighting=dict(ambient=0.55, diffuse=0.8))
parts = [mesh(G, "#4a90d9", 0.3, "gas volume"), mesh(tm(g["vf"]), "#d9534f", 1, "vortex finder 1"),
         mesh(tm(mirror_m(g["vf"])), "#d9534f", 1, "vortex finder 2"),
         mesh(tm(ramp_for(inlet1)), "#f0ad4e", 1, "ramp 1"), mesh(tm(mirror_m(ramp_for(inlet2_local))), "#f0ad4e", 1, "ramp 2")]
fig = go.Figure(parts)
fig.update_layout(scene=dict(aspectmode="data", xaxis_title="x north, m", yaxis_title="y west, m", zaxis_title="z, m"),
                  margin=dict(l=0, r=0, t=30, b=0), title="Upper system gas volume, draft 11.12.2026")
fig.write_html(os.path.join(OUT, "system_3d.html"), include_plotlyjs=True)
