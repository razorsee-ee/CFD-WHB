"""Gas-side pressure drop over each tube bundle (porous zone) from the latest written fields.

python model/bundle_dp.py <case_dir>          -> prints a table, writes <case_dir>/bundle_dp.json

dp = area mean of static p in the cell layer next to the bundle on the upstream side minus the same on the
downstream side, over the bundle height (bundle bottom .. ceiling, 0.3 m margins) and the full width.
Gas flow through the bundle is taken from summary.json (whb_summary.py, through_pct). dp_66 rescales dp to
66 kg/s through the bundle (the Aspen EDR SH IIIb case, docs/edr/compare.md) with dp ~ m^2.
"""
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import geometry as g

case = Path(sys.argv[1])
info = dict(l.split(" ", 1) for l in (case / "case_info.txt").read_text(encoding="utf-8").splitlines() if " " in l)
MDOT = float(info["MDOT"])
summ = json.loads((case / "summary.json").read_text(encoding="utf-8"))


def latest_time():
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


t = latest_time()
C, p, V = (read_internal(t / f) for f in ("C", "p", "Vc"))
STAGE = {"SH1": "SH IIIb", "SH2": "SH IIIa", "SH3": "SH II", "SH4": "SH I", "EVAP": "EVAP"}
z0, z1 = g.Z_HOP + 0.3, g.Z_CEIL - 0.3
band = [i for i, c in enumerate(C) if z0 <= c[2] <= z1]


def layer_mean(xc):
    s = a = 0.0
    for i in band:
        if abs(C[i][0] - xc) < 1e-4:
            s += p[i] * V[i]
            a += V[i]
    return s / a


res = {}
print("bundle   cells_x  dp, Pa  gas through, kg/s  dp at 66 kg/s, Pa")
for n, x0, x1 in g.BUNDLES:
    xs = sorted({round(C[i][0], 5) for i in band})
    inside = [x for x in xs if x0 < x < x1]
    xu = max(x for x in xs if x < x0)
    xd = min(x for x in xs if x > x1)
    dp = layer_mean(xu) - layer_mean(xd)
    m = summ["through_pct"][n] / 100 * MDOT
    dp66 = dp * (66.0 / m) ** 2
    res[n] = dict(stage=STAGE[n], dp_Pa=dp, m_kg_s=m, dp66_Pa=dp66, cells_x=len(inside), x_up=xu, x_dn=xd)
    print(f"{STAGE[n]:8s} {len(inside):6d} {dp:8.1f} {m:12.1f} {dp66:16.1f}")
(case / "bundle_dp.json").write_text(json.dumps(res, indent=1))
