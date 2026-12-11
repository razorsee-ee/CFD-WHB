"""Streamline 'cloud' from the two cyclone inlets.
  python3 -I streams_upper.py dict CASE          -> CASE/system/streams (seed grid in both inlet ducts)
  foamPostProcess -solver incompressibleFluid -dict system/streams -latestTime
  python3 -I streams_upper.py plot CASE TIME STL OUTDIR  -> streams_*.png, streams_3d.html"""
import sys, os, math, glob, runpy
import numpy as np
mode, case = sys.argv[1], sys.argv[2]
here = os.path.dirname(os.path.abspath(__file__))
if mode == "dict":
    sys.argv = ["x", "/tmp/_sp"]
    sp = runpy.run_path(os.path.join(here, "system_plan.py")); g = sp["g"]
    A_out, A_in, P_out, P_in = sp["A_out"], sp["A_in"], sp["P_out"], sp["P_in"]
    pts = []
    for k, (z0, z1) in enumerate([(g["IN_Z0"], g["Z_ROOF"]), (g["Z_ROOF"] - 3.485, g["Z_ROOF"])]):
        a = A_out + 0.75 * (P_out - A_out); b = A_in + 0.75 * (P_in - A_in)   # section 3/4 of the way to the furnace
        for s in np.linspace(0.1, 0.9, 7):
            q = a + s * (b - a)
            if k == 1: q = sp["mirror"](q)
            for z in np.linspace(z0 + 0.25, z1 - 0.25, 6):
                pts.append(f"({q[0]:.3f} {q[1]:.3f} {z:.3f})")
    open(os.path.join(case, "system", "streams"), "w").write(f"""FoamFile {{ format ascii; class dictionary; object streams; }}
streams
{{
    type streamlines; libs ("libfieldFunctionObjects.so");
    executeControl writeTime; writeControl writeTime; setFormat vtk;
    lifeTime 400000; nSubCycle 5; cloudName particleTracks;
    direction forward; fields (U p);
    seedSampleSet {{ type points; ordered yes; points ({' '.join(pts)}); }}
}}
""")
    print(f"{len(pts)} seeds")
    sys.exit()
tm, stl, out = sys.argv[3:6]
import trimesh
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
os.makedirs(out, exist_ok=True)
f = sorted(glob.glob(os.path.join(case, "postProcessing", "streams", tm, "*.vtk")))
f = [x for x in f if "U" in os.path.basename(x)] or f
txt = open(f[0]).read().split()
i = txt.index("POINTS"); n = int(txt[i + 1]); P = np.array(txt[i + 3:i + 3 + 3 * n], float).reshape(-1, 3)
j = txt.index("LINES"); nl = int(txt[j + 1]); k = j + 3; lines = []
for _ in range(nl):
    m = int(txt[k]); lines.append(np.array(txt[k + 1:k + 1 + m], int)); k += 1 + m
# U point data (FIELD format: 'U 3 n float' then values)
try:
    q = txt.index("U", k)
    nn = int(txt[q + 2]); Uv = np.array(txt[q + 4:q + 4 + 3 * nn], float).reshape(-1, 3); sp_ = np.linalg.norm(Uv, axis=1)
except Exception:
    sp_ = np.zeros(len(P))
print(f"{nl} streamlines, {n} points, speed range {sp_.min():.1f}..{sp_.max():.1f}")
mesh = trimesh.load(stl)
edges = mesh.edges_unique[mesh.face_adjacency_edges[mesh.face_adjacency_angles > math.radians(40)]] if len(mesh.face_adjacency) else []
views = [("plan", lambda p: (-p[:, 1], p[:, 0]), "east, m", "north, m"),
         ("side", lambda p: (-p[:, 0], p[:, 2]), "south, m", "z, m"),
         ("front", lambda p: (-p[:, 1], p[:, 2]), "east, m", "z, m")]
for name, pr, xl, yl in views:
    fig, ax = plt.subplots(figsize=(12, 10), dpi=120)
    from matplotlib.collections import PolyCollection
    T = mesh.vertices[mesh.faces].reshape(-1, 3); tx, ty = pr(T)
    ax.add_collection(PolyCollection(np.stack([tx, ty], 1).reshape(-1, 3, 2), facecolors=(0.5, 0.5, 0.5, 0.025), edgecolors="none"))
    for L in lines:
        x, y = pr(P[L]); seg = np.stack([np.stack([x[:-1], y[:-1]], 1), np.stack([x[1:], y[1:]], 1)], 1)
        lc = LineCollection(seg, cmap="turbo", norm=plt.Normalize(0, 60), lw=0.6); lc.set_array(0.5 * (sp_[L][:-1] + sp_[L][1:])); ax.add_collection(lc)
    ax.autoscale(); ax.set_aspect("equal"); ax.set_xlabel(xl); ax.set_ylabel(yl)
    fig.colorbar(lc, ax=ax, shrink=0.7, label="|U|, m/s"); ax.set_title(f"Streamlines from both cyclone inlets ({name} view)")
    fig.savefig(os.path.join(out, f"streams_{name}.png"), bbox_inches="tight"); plt.close(fig)
import plotly.graph_objects as go
tr = [go.Mesh3d(x=mesh.vertices[:, 0], y=mesh.vertices[:, 1], z=mesh.vertices[:, 2], i=mesh.faces[:, 0], j=mesh.faces[:, 1], k=mesh.faces[:, 2],
                color="#9ab", opacity=0.12, name="gas volume", hoverinfo="skip")]
for L in lines[::1]:
    L = L[::4]
    tr.append(go.Scatter3d(x=P[L, 0], y=P[L, 1], z=P[L, 2], mode="lines", line=dict(color=sp_[L], colorscale="Turbo", cmin=0, cmax=60, width=3),
                           showlegend=False, hoverinfo="skip"))
fig = go.Figure(tr); fig.update_layout(scene=dict(aspectmode="data"), margin=dict(l=0, r=0, t=30, b=0), title="Streamlines from the cyclone inlets")
fig.write_html(os.path.join(out, "streams_3d.html"), include_plotlyjs=True)
