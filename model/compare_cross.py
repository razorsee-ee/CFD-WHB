"""Cross-sections (y-z planes) in every gap between bundles for several boiler cases, common scales.

python model/compare_cross.py <out_prefix> "<label>=<case_dir>" ...
Writes <out_prefix>_T.png (gas temperature) and <out_prefix>_Ux.png (velocity along the boiler:
negative = back-flow, gas under the bundle bottoms visible as a fast layer over the hopper).
Rows: cases; columns: gaps before SH IIIb, SH IIIa, SH II, SH I and after SH I.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import geometry as g
from compare_long import latest, read

BX = {n: (x0, x1) for n, x0, x1 in g.BUNDLES}
GAPS = [("before SH IIIb", 0.5 * (BX["EVAP"][1] + BX["SH1"][0])),
        ("before SH IIIa", 0.5 * (BX["SH1"][1] + BX["SH2"][0])),
        ("before SH II", 0.5 * (BX["SH2"][1] + BX["SH3"][0])),
        ("before SH I", 0.5 * (BX["SH3"][1] + BX["SH4"][0])),
        ("after SH I", BX["SH4"][1] + 0.45)]
T_LEV = np.linspace(400, 760, 37)
UX_LEV = np.linspace(-6, 15, 43)


def load(case):
    info = dict(l.split(" ", 1) for l in (case / "case_info.txt").read_text().splitlines() if " " in l)
    t = latest(case)
    C, U, T = read(t / "C"), read(t / "U"), read(t / "T") - 273.15
    return dict(C=C, Ux=U[:, 0], T=T, res=float(info.get("RES", 0.3)),
                R=(float(info["duct_R"]), float(info["wall_R"]), float(info["bundle_R"])))


def plane(c, xc):
    x, y, z = c["C"].T
    res = c["res"]
    best = {}
    for i in np.where(np.abs(x - xc) < res * 0.75)[0]:
        key = (round(y[i] / (res * 0.25)), round(z[i] / (res * 0.25)))
        if key not in best or abs(x[i] - xc) < abs(x[best[key]] - xc):
            best[key] = i
    return np.array(sorted(best.values()))


def figure(cases, field, lev, cmap, clabel, title, out):
    n = len(cases)
    zmin = min(c["C"][:, 2].min() for _, c in cases)
    fig, axs = plt.subplots(n, len(GAPS), figsize=(2.2 * len(GAPS) + 1.5, 5.2 * n), squeeze=False,
                            sharex=True, sharey=True)
    for r, (lab, c) in enumerate(cases):
        for k, (gname, xc) in enumerate(GAPS):
            ax = axs[r, k]
            idx = plane(c, xc)
            y, z, f = c["C"][idx, 1], c["C"][idx, 2], c[field][idx]
            tri = mtri.Triangulation(y, z)
            yt, zt = y[tri.triangles], z[tri.triangles]
            tri.set_mask(np.max(np.hypot(yt - np.roll(yt, 1, 1), zt - np.roll(zt, 1, 1)), axis=1) > 3 * c["res"])
            cs = ax.tricontourf(tri, np.clip(f, lev[0], lev[-2]), lev, cmap=cmap)
            ax.axhline(g.Z_HOP, color="w", ls="--", lw=0.8)
            ax.set_aspect("equal")
            ax.set_xlim(-g.W / 2, g.W / 2)
            ax.set_ylim(zmin, g.Z_CEIL)
            ax.set_xticks([])
            if k == 0:
                ax.set_ylabel(f"{lab}\nR {c['R'][0]}/{c['R'][1]}/{c['R'][2]}\nz, m", fontsize=10)
            if r == 0:
                ax.set_title(f"{gname}\nx = {xc:.1f} m", fontsize=10)
    fig.colorbar(cs, ax=axs, label=clabel, shrink=0.6, pad=0.01)
    fig.suptitle(title, x=0.01, y=0.93, ha="left", fontsize=12)
    fig.text(0.01, 0.005, "Dashed line: bundle bottoms (hopper tops). Width of each panel = boiler width 4.67 m. "
             "Deposit R ducts/walls/tubes in m²K/W.", fontsize=9, color="#555555")
    fig.savefig(out, dpi=80, bbox_inches="tight")
    print("written", out)


def main():
    pre = sys.argv[1]
    cases = [(a.split("=", 1)[0], load(Path(a.split("=", 1)[1]))) for a in sys.argv[2:]]
    figure(cases, "T", T_LEV, "inferno", "T, °C",
           "Gas temperature in the gaps between bundles (cross-sections, looking along the gas flow)", pre + "_T.png")
    figure(cases, "Ux", UX_LEV, "RdBu_r", "Ux along the boiler, m/s",
           "Gas velocity along the boiler in the gaps: flow over the bundle bottoms vs under them", pre + "_Ux.png")


if __name__ == "__main__":
    main()
