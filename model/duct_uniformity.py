"""Flow uniformity in the vertical duct (shaft) and at the entry to the boiler from the latest written fields.

python model/duct_uniformity.py <case_dir> [<case_dir> ...]   -> table; writes <case>/duct_uniformity.json
python model/duct_uniformity.py --plot out.png <case_dir> ...   -> also velocity profiles of all cases

Shaft sections z = const (0 < x < SHAFT): downward velocity w = -Uz, volume-weighted over the width y and a
band of +-0.3 m in z, in 0.3 m bins along x. Uniformity index UI = 1 - sum|w - w_mean| A / (2 |w_mean| A) (1 = plug
flow), w_max / w_mean, share of the section with back flow (w < 0).
Boiler entry: vertical section x = SHAFT + 1 m (left of the evaporator), Ux over z from the hopper top to the
ceiling, the same metrics, in 0.3 m bins along z.
"""
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import geometry as g

BIN = 0.3
Z_SHAFT = (33.0, 31.0, 29.0, 27.0, 25.0, 23.0, 21.0)
X_ENTRY = g.SHAFT + 1.0


def latest_time(case):
    ts = [p for p in case.iterdir() if p.is_dir() and re.fullmatch(r"[0-9.e+-]+", p.name) and float(p.name) > 0]
    return max(ts, key=lambda p: float(p.name))


def read_internal(path):
    txt = path.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"internalField\s+(uniform|nonuniform)", txt)
    body = txt[m.end():]
    m2 = re.search(r"(\d+)\s*\(", body)
    n = int(m2.group(1))
    body = body[m2.end():]
    if body.lstrip().startswith("("):
        return [[float(x) for x in v.split()] for v in re.findall(r"\(([^()]+)\)", body)[:n]]
    return [float(x) for x in body.split(")")[0].split()[:n]]


def profile(cells, coord, lo, hi):
    """volume-weighted mean of the normal velocity in bins of coord between lo and hi -> [(centre, v)]"""
    nb = max(1, round((hi - lo) / BIN))
    db = (hi - lo) / nb
    s, a = [0.0] * nb, [0.0] * nb
    for c, v, vol in cells:
        k = min(nb - 1, max(0, int((c - lo) / db)))
        s[k] += v * vol
        a[k] += vol
    return [(lo + (k + 0.5) * db, s[k] / a[k]) for k in range(nb) if a[k] > 0]


def metrics(prof):
    w = [v for _, v in prof]
    m = sum(w) / len(w)
    ui = 1 - sum(abs(v - m) for v in w) / (2 * abs(m) * len(w))
    return dict(mean=m, UI=ui, max_mean=max(w) / m, back=sum(1 for v in w if v < 0) / len(w))


def analyse(case):
    t = latest_time(case)
    C, U, V = (read_internal(t / f) for f in ("C", "U", "Vc"))
    # cells of blockage zones (porous vanes / skirts) are not gas: drop them from the sections
    blocked = set()
    zf = case / "constant/polyMesh/cellZones"
    if zf.exists():
        for m in re.finditer(r"(VANES|SKIRTS)\s*\{[^{}]*?cellLabels\s+List<label>\s+(\d+)\s*\(([^)]*)\)",
                             zf.read_text(encoding="utf-8"), re.S):
            blocked.update(int(x) for x in m.group(3).split())
    keep = [i not in blocked for i in range(len(C))]
    res = {"shaft": {}, "entry": {}}
    for zl in Z_SHAFT:
        cells = [(C[i][0], -U[i][2], V[i]) for i in range(len(C))
                 if keep[i] and abs(C[i][2] - zl) <= 0.3 and 0 < C[i][0] < g.SHAFT]
        pr = profile(cells, 0, 0.0, g.SHAFT)
        res["shaft"][str(zl)] = dict(profile=pr, **metrics(pr))
    cells = [(C[i][2], U[i][0], V[i]) for i in range(len(C))
             if keep[i] and abs(C[i][0] - X_ENTRY) <= 0.3 and g.Z_HOP < C[i][2] < g.Z_CEIL]
    pr = profile(cells, 0, g.Z_HOP, g.Z_CEIL)
    res["entry"] = dict(profile=pr, **metrics(pr))
    # a vane crossing the section splits it: the index then describes the split flow, not uniformity
    res["entry"]["crossed"] = any(not keep[i] and abs(C[i][0] - X_ENTRY) <= 0.3 and g.Z_HOP < C[i][2] < g.Z_CEIL
                                  for i in range(len(C)))
    for zl in Z_SHAFT:
        res["shaft"][str(zl)]["crossed"] = any(not keep[i] and abs(C[i][2] - zl) <= 0.3 and 0 < C[i][0] < g.SHAFT
                                               for i in range(len(C)))
    (case / "duct_uniformity.json").write_text(json.dumps(res, indent=1))
    return res


args = sys.argv[1:]
plot = None
if args and args[0] == "--plot":
    plot, args = args[1], args[2:]
out = {}
print(f"{'case':24s} " + " ".join(f"z{z:<5g}" for z in Z_SHAFT) + "  entry   (UI; back-flow share in brackets)")
for c in args:
    r = analyse(Path(c))
    out[c] = r
    print(f"{Path(c).name:24s} " + " ".join(f"{r['shaft'][str(z)]['UI']:.2f}({r['shaft'][str(z)]['back']:.1f})"
                                            for z in Z_SHAFT) + f"  {r['entry']['UI']:.2f}({r['entry']['back']:.1f})")
if plot:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    zs = (33.0, 29.0, 25.0, 21.0)
    fig, ax = plt.subplots(1, len(zs) + 1, figsize=(3.2 * (len(zs) + 1), 4))
    for c, r in out.items():
        for k, z in enumerate(zs):
            pr = r["shaft"][str(z)]["profile"]
            ax[k].plot([p[0] for p in pr], [p[1] for p in pr], "o-", ms=3,
                       label=f"{Path(c).name} UI {r['shaft'][str(z)]['UI']:.2f}")
        pr = r["entry"]["profile"]
        ax[-1].plot([p[1] for p in pr], [p[0] for p in pr], "o-", ms=3, label=f"{Path(c).name} UI {r['entry']['UI']:.2f}")
    for k, z in enumerate(zs):
        ax[k].set(title=f"shaft, z = {z:g} m", xlabel="x, m", ylabel="w = -Uz, m/s")
    ax[-1].set(title=f"boiler entry, x = {X_ENTRY:.1f} m", xlabel="Ux, m/s", ylabel="z, m")
    for a_ in ax:
        a_.grid(alpha=0.3)
        a_.axhline(0, c="k", lw=0.6) if a_ is not ax[-1] else a_.axvline(0, c="k", lw=0.6)
        a_.legend(fontsize=6)
    plt.tight_layout()
    plt.savefig(plot, dpi=110)
