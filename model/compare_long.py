"""Side-by-side longitudinal sections (mid-width) of several boiler cases with common colour scales.

python model/compare_long.py <out.png> "<label>=<case_dir>" ...

Rows: cases; columns: T, |U| with arrows, p_rgh relative to the outlet. Row titles: gas outlet T,
steam outlet T, heat (gas / SH) and pressure drop from summary.json.
"""
import json
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import geometry as g

T_LEV = np.linspace(400, 760, 37)
U_LEV = np.linspace(0, 15, 31)


def latest(case):
    ts = [p for p in case.iterdir() if p.is_dir() and re.fullmatch(r"[0-9.e+-]+", p.name) and float(p.name) > 0]
    return max(ts, key=lambda p: float(p.name))


def read(path):
    txt = path.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", txt)
    n, body = int(m.group(2)), txt[m.end():]
    if m.group(1) == "vector":
        return np.array([[float(v) for v in s.split()] for s in re.findall(r"\(([^()]+)\)", body)[:n]])
    return np.array([float(v) for v in body.split(")")[0].split()[:n]])


def width(zz):
    return np.where(zz >= g.Z_HOP, g.W, g.W_HOP_BOT + (g.W - g.W_HOP_BOT) * zz / g.Z_HOP)


def load(case):
    info = dict(l.split(" ", 1) for l in (case / "case_info.txt").read_text().splitlines() if " " in l)
    res, ny = float(info.get("RES", 0.3)), int(float(info.get("NY", 12)))
    t = latest(case)
    C, U, T, pr = read(t / "C"), read(t / "U"), read(t / "T") - 273.15, read(t / "p_rgh")
    x, y, z = C.T
    sel = (y > 0) & (y < width(z) / ny * 1.01)
    p = pr[sel]
    p = p - np.median(p[x[sel] > x.max() - 1.0])           # relative to the outlet
    S = json.loads((case / "summary.json").read_text())
    R = (float(info["duct_R"]), float(info["wall_R"]), float(info["bundle_R"]))
    return dict(x=x[sel], z=z[sel], T=T[sel], U=U[sel], p=p, res=res, S=S, R=R)


def main():
    out = Path(sys.argv[1])
    cases = [(a.split("=", 1)[0], load(Path(a.split("=", 1)[1]))) for a in sys.argv[2:]]
    p_hi = max(np.percentile(c["p"], 99) for _, c in cases)
    P_LEV = np.linspace(0, np.ceil(p_hi / 10) * 10, 41)
    n = len(cases)
    fig, axs = plt.subplots(n, 3, figsize=(19, 5.6 * n), squeeze=False)
    for row, (lab, c) in zip(axs, cases):
        tri = mtri.Triangulation(c["x"], c["z"])
        xt, zt = c["x"][tri.triangles], c["z"][tri.triangles]
        tri.set_mask(np.max(np.hypot(xt - np.roll(xt, 1, 1), zt - np.roll(zt, 1, 1)), axis=1) > 3 * c["res"])
        for ax, f, lev, cmap, cl in ((row[0], c["T"], T_LEV, "inferno", "T, °C"),
                                     (row[1], np.linalg.norm(c["U"], axis=1), U_LEV, "viridis", "|U|, m/s"),
                                     (row[2], c["p"], P_LEV, "coolwarm", "p − p_outlet, Pa")):
            cs = ax.tricontourf(tri, np.clip(f, lev[0], lev[-2]), lev, cmap=cmap)
            plt.colorbar(cs, ax=ax, label=cl, pad=0.01, shrink=0.85)
            for nme, x0, x1 in g.BUNDLES:
                ax.add_patch(plt.Rectangle((x0, g.Z_HOP), x1 - x0, g.BUNDLE_DEPTH, fill=False,
                                           ec="w" if nme != "EVAP" else "lime", lw=0.8))
            ax.set_aspect("equal")
            ax.set_xlabel("x, m (gas flow →)")
            ax.set_ylabel("z, m")
        k = np.arange(len(c["x"]))[:: max(1, len(c["x"]) // 600)]
        row[1].quiver(c["x"][k], c["z"][k], c["U"][k, 0], c["U"][k, 2], color="w", scale=300, width=0.002, alpha=0.8)
        S = c["S"]
        row[0].set_title(f"{lab}: deposit R ducts/walls/tubes {c['R'][0]}/{c['R'][1]}/{c['R'][2]} m²K/W",
                         loc="left", fontsize=11, fontweight="bold")
        row[1].set_title(f"gas out {S['T_out_patch']:.0f} °C, steam out {S['steam_out']:.0f} °C (no spray control)",
                         loc="left", fontsize=11)
        thr = "/".join(f"{S['through_pct'][b]:.0f}" for b in ("EVAP", "SH1", "SH2", "SH3", "SH4"))
        row[2].set_title(f"Q gas {S['Q_gas_MW']:.1f} MW, SH {S['Q_sh_MW']:.1f} MW, Δp {S['dp_Pa']:.0f} Pa; "
                         f"through bundles {thr} %", loc="left", fontsize=10)
    fig.suptitle("Boiler longitudinal section at mid-width: clean / intermediate / fouled (same colour scales)",
                 x=0.01, ha="left", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.975))
    fig.savefig(out, dpi=80)
    print("written", out)


if __name__ == "__main__":
    main()
