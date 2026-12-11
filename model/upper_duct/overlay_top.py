"""Overlay the model plan on a 3D top-view screenshot (furnace up), aligned on the cyclone-2 (left) outlet axis,
with the line between the two outlet axes horizontal and the measured 6.1 m between them.
Usage: python3 -I overlay_top.py SHOT.png X_LEFT Y_LEFT X_RIGHT Y_RIGHT OUT.png  (pixel centres of the two outlet pipes)"""
import runpy, sys, os, math
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
shot, xl, yl, xr, yr, out = sys.argv[1], *map(float, sys.argv[2:6]), sys.argv[6]
here = os.path.dirname(os.path.abspath(__file__))
sys.argv = ["x", "/tmp/_ov"]
sg = runpy.run_path(os.path.join(here, "system_geom.py"))
g, mirror = sg["g"], sg["mirror"]
vf1 = np.array(g["VF_OFF"]); vf2 = mirror(vf1)
pl_r, pl_l = np.array([xr, yr]), np.array([xl, yl])
scale = np.linalg.norm(pl_r - pl_l) / np.linalg.norm(vf1 - vf2)        # px per m
# model -> image: vf2 -> left, vf1 -> right (a similarity with reflection, since image y goes down)
a_m = math.atan2(*(vf1 - vf2)[::-1]); a_i = math.atan2(-(pl_r - pl_l)[1], (pl_r - pl_l)[0])
def to_img(p):
    q = np.asarray(p) - vf2
    # model plan drawn furnace-up: image right = -y, image up = x  ->  first map (x, y) -> (-y, x)
    q = np.array([-q[1], q[0]])
    vv = np.array([-(vf1 - vf2)[1], (vf1 - vf2)[0]]); a0 = math.atan2(vv[1], vv[0])
    rot = a_i - a0; c, s = math.cos(rot), math.sin(rot)
    q = np.array([c * q[0] - s * q[1], s * q[0] + c * q[1]]) * scale
    return np.array([pl_l[0] + q[0], pl_l[1] - q[1]])
im = Image.open(shot)
fig, ax = plt.subplots(figsize=(im.size[0] / 100, im.size[1] / 100), dpi=100)
ax.imshow(im); ax.set_axis_off()
th = np.linspace(0, 2 * np.pi, 200)
def circ(c, r, **kw):
    pts = np.array([to_img(np.asarray(c) + r * np.array([math.cos(t), math.sin(t)])) for t in th]); ax.plot(pts[:, 0], pts[:, 1], **kw)
def poly(ps, **kw):
    pts = np.array([to_img(p) for p in list(ps) + [ps[0]]]); ax.plot(pts[:, 0], pts[:, 1], **kw)
kw = dict(color="magenta", lw=1.5)
for tr in (lambda p: np.asarray(p), mirror):
    circ(tr(np.zeros(2)), 2.5, **kw)                                   # body ID
    circ(tr(vf1), g["VF_RI"], color="magenta", lw=1, ls="--")
    poly([tr(np.array(p)) for p in sg["inlet_poly"](0.0)], color="cyan", lw=1.5)
sp = sg["sp"]
for b in (sp["box1"], sp["branch1"], sp["box2"], sp["box2w"]):
    poly(b, color="yellow", lw=1.5)
poly(sp["chamber"], color="orange", lw=1.5)
circ(sg["F"], 3.35, color="orange", lw=1)
ax.set_xlim(0, im.size[0]); ax.set_ylim(im.size[1], 0)
fig.savefig(out, bbox_inches="tight", pad_inches=0)
print(f"scale {scale:.1f} px/m")
