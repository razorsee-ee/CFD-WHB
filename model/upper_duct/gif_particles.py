"""Animated GIF of the particle cloud (frames.npz from track_particles.py with FRAMES=dt).
Usage: xvfb-run -a python3 gif_particles.py TRACK_DIR WALLS_VTK OUTDIR [JET_VTK]"""
import sys, os, math
import numpy as np
import pyvista as pv
from PIL import Image
trk, wv, out = sys.argv[1:4]; jv = sys.argv[4] if len(sys.argv) > 4 else None
os.makedirs(out, exist_ok=True)
F = np.load(os.path.join(trk, "frames.npz")); fr, d, dt = F["frames"], F["d"] * 1e6, float(F["dt"])
walls = pv.read(wv); jet = pv.read(jv) if jv and os.path.exists(jv) else None
c0 = np.array([1.0, 3.25, 51.0])
def cam(az, el, dist):
    a, e = math.radians(az), math.radians(el)
    return [tuple(c0 + dist * np.array([math.cos(e) * math.cos(a), math.cos(e) * math.sin(a), math.sin(e)])), tuple(c0), (0, 0, 1)]
for vn, cp in [("iso_SE", cam(315, 25, 36)), ("from_south", cam(180, 3, 34)), ("top", cam(0, 89.9, 38))]:
    p = pv.Plotter(off_screen=True, window_size=(1000, 800)); p.set_background("white")
    p.add_mesh(walls, color="lightgrey", opacity=0.12)
    if jet is not None: p.add_mesh(jet, color="red")
    p.camera_position = cp
    imgs = []
    actor = txt = None
    for i in range(len(fr)):
        ok = ~np.isnan(fr[i, :, 0])
        cloud = pv.PolyData(fr[i, ok].astype(float)); cloud["size_um"] = d[ok]
        if actor is not None: p.remove_actor(actor); p.remove_actor(txt)
        actor = p.add_mesh(cloud, scalars="size_um", cmap="plasma", clim=(10, 150), log_scale=True, point_size=4,
                           render_points_as_spheres=True, show_scalar_bar=(i == 0),
                           scalar_bar_args=dict(title="size, um", fmt="%.0f", position_x=0.85, position_y=0.15, vertical=True, height=0.7))
        txt = p.add_text(f"t = {(i + 1) * dt:4.1f} s   particles inside: {ok.sum()} / {len(ok)}", font_size=11, color="black")
        p.render(); imgs.append(Image.fromarray(p.screenshot(return_img=True)).convert("P", palette=Image.ADAPTIVE, colors=128))
    p.close()
    imgs[0].save(os.path.join(out, f"particles_{vn}.gif"), save_all=True, append_images=imgs[1:], duration=100, loop=0, optimize=True)
    print(vn, len(imgs), "frames")
