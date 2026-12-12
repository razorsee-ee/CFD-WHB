"""Animated GIF of the particle cloud (frames.npz from track_particles.py with FRAMES=dt), with a side panel:
per size fraction, how many particles left down (captured, cone/dipleg), up (vortex finder) or are still inside.
Usage: xvfb-run -a python3 gif_particles.py TRACK_DIR WALLS_VTK OUTDIR [JET_VTK]"""
import sys, os, math
import numpy as np
import pyvista as pv
from PIL import Image
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
trk, wv, out = sys.argv[1:4]; jv = sys.argv[4] if len(sys.argv) > 4 else None
os.makedirs(out, exist_ok=True)
F = np.load(os.path.join(trk, "frames.npz")); fr, d, dt = F["frames"], F["d"] * 1e6, float(F["dt"])
st = F["state"] if "state" in F.files else np.where(np.isnan(fr[:, :, 0]), 1, 0).astype(np.int8)
walls = pv.read(wv); jet = pv.read(jv) if jv and os.path.exists(jv) else None
b = walls.bounds; c0 = np.array([(b[0] + b[1]) / 2, (b[2] + b[3]) / 2, (b[4] + b[5]) / 2])
span = max(b[1] - b[0], b[3] - b[2], b[5] - b[4])
sizes = np.unique(d)
H = 800
def panel(i):
    """Bar panel for frame i: counts per size leaving down / up / still inside."""
    s = st[i]; dpi = 100
    fig, ax = plt.subplots(figsize=(4.6, H / dpi), dpi=dpi)
    y = np.arange(len(sizes))
    dn = np.array([np.sum((d == z) & (s == 1)) for z in sizes]); upc = np.array([np.sum((d == z) & (s == 2)) for z in sizes])
    ins = np.array([np.sum((d == z) & (s == 0)) for z in sizes]); bk = np.array([np.sum((d == z) & (s == 3)) for z in sizes])
    ax.barh(y, dn, color="#3b6fb6", label="down (cone, captured)")
    ax.barh(y, upc, left=dn, color="#d6452b", label="up (vortex finder)")
    ax.barh(y, ins, left=dn + upc, color="#c8c8c8", label="still inside")
    if bk.any(): ax.barh(y, bk, left=dn + upc + ins, color="#8c6d31", label="back to furnace")
    for j in range(len(sizes)):
        n = dn[j] + upc[j] + ins[j] + bk[j]
        ax.text(n * 1.01, y[j], f"up {100 * upc[j] / n:.0f} %", va="center", fontsize=9, color="#d6452b")
    ax.set_yticks(y); ax.set_yticklabels([f"{z:.0f} um" for z in sizes]); ax.invert_yaxis()
    ax.set_xlim(0, (dn + upc + ins + bk).max() * 1.35); ax.set_xlabel("particles")
    tot = len(s)
    ax.set_title(f"t = {(i + 1) * dt:4.1f} s\nleft down {np.sum(s == 1)}, up {np.sum(s == 2)}, inside {np.sum(s == 0)} / {tot}", fontsize=10)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), fontsize=8, ncol=1, frameon=False)
    fig.tight_layout(); fig.canvas.draw(); img = np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy(); plt.close(fig)
    return img
panels = [panel(i) for i in range(len(fr))]
def cam(az, el, dist):
    a, e = math.radians(az), math.radians(el)
    return [tuple(c0 + dist * np.array([math.cos(e) * math.cos(a), math.cos(e) * math.sin(a), math.sin(e)])), tuple(c0), (0, 0, 1)]
for vn, cp in [("iso_SE", cam(315, 25, 1.7 * span)), ("from_south", cam(180, 3, 1.6 * span)), ("top", cam(0, 89.9, 1.8 * span))]:
    p = pv.Plotter(off_screen=True, window_size=(900, H)); p.set_background("white")
    p.add_mesh(walls, color="lightgrey", opacity=0.12)
    if jet is not None: p.add_mesh(jet, color="red")
    p.camera_position = cp
    imgs = []
    actor = None
    for i in range(len(fr)):
        ok = ~np.isnan(fr[i, :, 0])
        if actor is not None: p.remove_actor(actor); actor = None
        if ok.any():
            cloud = pv.PolyData(fr[i, ok].astype(float)); cloud["size_um"] = d[ok]
            actor = p.add_mesh(cloud, scalars="size_um", cmap="plasma", clim=(10, 150), log_scale=True, point_size=4,
                               render_points_as_spheres=True, show_scalar_bar=(i == 0),
                               scalar_bar_args=dict(title="size, um", fmt="%.0f", position_x=0.86, position_y=0.15, vertical=True, height=0.7))
        p.render(); im3 = p.screenshot(return_img=True)
        pn = np.asarray(Image.fromarray(panels[i]).resize((int(panels[i].shape[1] * H / panels[i].shape[0]), H)))
        imgs.append(Image.fromarray(np.concatenate([im3[:H], pn], 1)).convert("P", palette=Image.ADAPTIVE, colors=128))
    p.close()
    imgs[0].save(os.path.join(out, f"particles_{vn}.gif"), save_all=True, append_images=imgs[1:], duration=100, loop=0, optimize=True)
    imgs[-1].convert("RGB").save(os.path.join(out, f"particles_{vn}_last.png"))
    print(vn, len(imgs), "frames")
