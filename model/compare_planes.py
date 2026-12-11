"""Cross-sections of |U| across the duct width for several runs (rows = runs, columns = sections).

python model/compare_planes.py <out.png> "<case_dir>|<label>" ...

Sections: inclined duct normal to its axis (mid-length), vertical duct at z 33 / 27 / 21 (x-y planes),
entry to the boiler at x 4.7 (y-z plane). Cells within half a cell of the plane, latest time.
"""
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import geometry as g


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


out = sys.argv[1]
cases = [c.split("|") for c in sys.argv[2:]]

# inclined duct: axis from the inlet to the bend, section through the mid point
pi, po = np.array(g.INLET_INNER), np.array(g.INLET_OUTER)
bi, bo = np.array(g.BEND_INNER), np.array(g.BEND_OUTER)
mid_in, mid_out = (pi + bi) / 2, (po + bo) / 2
ax_dir = (bi - pi) / np.linalg.norm(bi - pi)
SECS = [("наклонный газоход, середина", "incl", None),
        ("шахта z 33 м", "z", 33.0), ("шахта z 27 м", "z", 27.0), ("шахта z 21 м", "z", 21.0),
        ("вход в котёл x 4.7 м", "x", 4.7)]


def load(case):
    case = Path(case)
    t = latest_time(case)
    C = np.array(read_internal(t / "C"))
    U = np.array(read_internal(t / "U"))
    return C, np.linalg.norm(U, axis=1)


fig, axs = plt.subplots(len(cases), len(SECS), figsize=(3.4 * len(SECS), 3.1 * len(cases)), squeeze=False)
for r, (case, label) in enumerate(cases):
    C, M = load(case)
    for c, (title, kind, val) in enumerate(SECS):
        ax = axs[r][c]
        if kind == "z":
            sel = np.abs(C[:, 2] - val) < 0.16
            sel &= C[:, 0] < g.SHAFT + 0.01
            px, py, xl = C[sel, 0], C[sel, 1], "x, м (вдоль потока)"
        elif kind == "x":
            sel = (np.abs(C[:, 0] - val) < 0.16) & (C[:, 2] > 13)
            px, py, xl = C[sel, 2], C[sel, 1], "z, м"
        else:
            d = C[:, [0, 2]] - (mid_in + mid_out) / 2
            sel = np.abs(d @ ax_dir) < 0.16
            nrm = np.array([-ax_dir[1], ax_dir[0]])
            s = d @ nrm
            sel &= np.abs(s) < 3
            px, py, xl = s[sel], C[sel, 1], "глубина от оси, м (+ к верхней стенке)"
        if sel.sum() < 3:
            ax.set_axis_off()
            continue
        tc = ax.tricontourf(px, py, M[sel], levels=np.linspace(0, 25, 26), cmap="viridis", extend="max")
        m = M[sel]
        ax.set_title(f"{title}\nсред. {m.mean():.1f}, CoV {m.std() / m.mean() * 100:.0f} %", fontsize=8)
        ax.set_xlabel(xl, fontsize=7)
        ax.set_ylabel("y, м (восток +)" if c == 0 else "", fontsize=7)
        ax.tick_params(labelsize=6)
        ax.set_aspect("equal")
    axs[r][0].annotate(label, (-0.45, 0.5), xycoords="axes fraction", rotation=90, va="center", fontsize=10,
                       fontweight="bold")
fig.colorbar(tc, ax=axs, shrink=0.6, label="|U|, м/с")
fig.savefig(out, dpi=110, bbox_inches="tight")
print(out)
