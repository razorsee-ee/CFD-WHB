"""Large stacked longitudinal sections (|U|, T) of several runs on one colour scale."""
import os
import sys, re, json
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri
sys.path.insert(0, "model"); import geometry as g
Zh = g.Z_HOP
INS = {"none": [], "part": [((15.3, 15.3), (Zh, 4.4))],
       "floor": [((10.26, 17.175), (Zh, Zh)), ((19.382, 21), (Zh, Zh))]}
# python model/compare_long.py <out_dir> <tag> "<case dir under ~/run>|<label>|<none|part|floor>" ...
TAG, SUP = sys.argv[2], os.environ.get("SUP", "Уставки впрысков 275/320 °C")
cases = [(d, lab, INS[i]) for d, lab, i in (c.split("|") for c in sys.argv[3:])] or [
    ("c2_s275_3", "Без вставок", INS["none"]),
    ("c2_s275_part_3", "Сплошная перегородка x 15.3 до низа бункера", INS["part"]),
    ("c2_s275_floor_3", "Пол под пучками, провал под SH I", INS["floor"])]
def latest(c):
    return max((p for p in c.iterdir() if p.is_dir() and re.fullmatch(r"[0-9.e+-]+", p.name) and float(p.name) > 0), key=lambda p: float(p.name))
def read(p):
    txt = p.read_text(errors="replace"); m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", txt)
    n, b = int(m.group(2)), txt[m.end():]
    if m.group(1) == "vector":
        return np.array([[float(v) for v in s.split()] for s in re.findall(r"\(([^()]+)\)", b)[:n]])
    return np.array([float(v) for v in b.split(")")[0].split()[:n]])
def width(zz): return np.where(zz >= Zh, g.W, g.W_HOP_BOT + (g.W - g.W_HOP_BOT) * zz / Zh)
data = []
for d, lab, ins in cases:
    c = Path.home() / "run" / d; t = latest(c)
    C, U, T = read(t / "C"), read(t / "U"), read(t / "T") - 273.15
    x, y, z = C.T
    sel = (y > 0) & (y < width(z) / 12 * 1.01) & (x > -1) & (x < 24) & (z > 3) & (z < 22)
    s = json.load(open(c / "summary.json"))
    s["n_cells"] = len(C)
    data.append((lab, ins, x[sel], z[sel], U[sel], T[sel], s))
for key, lev, cm, title, fn in (("U", np.linspace(0, 15, 31), "viridis", "|U|, м/с", f"cmp{TAG}_U.png"),
                                ("T", np.linspace(250, 760, 52), "inferno", "T газа, °C", f"cmp{TAG}_T.png")):
    fig, axes = plt.subplots(len(data), 1, squeeze=False, figsize=(16, 9 * len(data)))
    for ax, (lab, ins, px, pz, Us, Ts, s) in zip(axes[:, 0], data):
        f = np.linalg.norm(Us, axis=1) if key == "U" else Ts
        tri = mtri.Triangulation(px, pz); xt, zt = px[tri.triangles], pz[tri.triangles]
        tri.set_mask(np.max(np.hypot(xt - np.roll(xt, 1, 1), zt - np.roll(zt, 1, 1)), axis=1) > 0.9)
        cs = ax.tricontourf(tri, np.clip(f, lev[0], lev[-2]), lev, cmap=cm)
        plt.colorbar(cs, ax=ax, label=title, pad=0.01, shrink=0.85)
        if key == "U":
            gx, gz = np.meshgrid(np.arange(0, 24, 0.7), np.arange(3.5, 22, 0.7))
            ux = mtri.LinearTriInterpolator(tri, Us[:, 0])(gx, gz); uz = mtri.LinearTriInterpolator(tri, Us[:, 2])(gx, gz)
            ax.quiver(gx, gz, ux, uz, color="w", scale=350, width=0.0016, alpha=0.85)
        for n, x0, x1 in g.BUNDLES:
            ax.add_patch(plt.Rectangle((x0, Zh), x1 - x0, g.BUNDLE_DEPTH, fill=False, ec="w", lw=1.2))
            ax.text((x0 + x1) / 2, Zh + g.BUNDLE_DEPTH + 0.2, {"EVAP": "EVAP", "SH1": "IIIb", "SH2": "IIIa", "SH3": "II", "SH4": "I"}[n],
                    ha="center", color="k", fontsize=12, weight="bold")
        for xs, zs in ins: ax.plot(xs, zs, c="red", lw=5)
        t = s["through_pct"]
        ax.set_title(f"{lab} ({s['n_cells'] / 1e3:.0f} тыс. ячеек)\nQ газа {s['Q_gas_MW']:.1f} МВт · Q SH {s['Q_sh_MW']:.2f} МВт · пар {s['steam_out']:.0f} °C, {s['steam_out_kg_s']:.2f} кг/с · "
                     f"газ вых. {s['T_out_patch']:.0f} °C · Δp {s['dp_Pa']:.0f} Па · через пучки "
                     + "/".join(f"{t[k]:.0f}" for k in ("EVAP", "SH1", "SH2", "SH3", "SH4")) + " %", fontsize=15)
        ax.set_aspect("equal"); ax.set_xlim(-1, 24); ax.set_ylim(3, 22); ax.set_xlabel("x, м"); ax.set_ylabel("z, м")
    fig.suptitle(f"{SUP}, продольный разрез по середине ширины — {title} (шкала общая)", fontsize=17)
    fig.tight_layout(rect=(0, 0, 1, 0.985)); fig.savefig(sys.argv[1] + "/" + fn, dpi=110); plt.close(fig)
