"""Gas-side pressure drop over each tube bundle (porous zone) from the latest written fields.

python model/bundle_dp.py <case_dir>          -> prints a table, writes <case_dir>/bundle_dp.json

dp = area mean of static p in the cell layer next to the bundle on the upstream side minus the same on the
downstream side, over the bundle height (bundle bottom .. ceiling, 0.3 m margins) and the full width.
Gas flow through the bundle is taken from summary.json (whb_summary.py, through_pct). dp_66 rescales dp to
66 kg/s through the bundle (the Aspen EDR SH IIIb case, docs/edr/compare.md) with dp ~ m^2.
Eu = dp / (n_rows * rho * u_max^2 / 2), u_max = U0 / 0.62 (G = m / (0.62 * W * depth)), rho at the
mass-weighted mean T in the zone; n_rows 12 (SH), 4 (EVAP) - same definition as docs/audit/bank_dp_handbooks.md.
T_in / T_out: mass-flux weighted gas T in the cell layers next to the bundle over the bundle height only
(z above the bundle bottoms, Ux > 0), i.e. not mixed with the gas passing under the bundle; also in the first and
last cell columns inside the zone, and dT = Q / (m cp) from the bundle heat for comparison.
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
C, p, V, T, U = (read_internal(t / f) for f in ("C", "p", "Vc", "T", "U"))
P_ABS, M_GAS = float(info["P_ABS"]), float(info["M_GAS"])
NROW = {"EVAP": 4}
ZN = {}
txt = (case / "constant/polyMesh/cellZones").read_text(encoding="utf-8")
for mm in re.finditer(r"(\w+)\s*\{[^{}]*?cellLabels\s+List<label>\s+(\d+)\s*\(([^)]*)\)", txt, re.S):
    ZN[mm.group(1)] = [int(x) for x in mm.group(3).split()]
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


full = [i for i, c in enumerate(C) if g.Z_HOP <= c[2] <= g.Z_CEIL]


def layer_T(xc):
    """mass-flux weighted T (C) in a cell layer over the bundle height (Ux > 0); the cell length along x is
    the same across a layer, so rho*Ux*V weights are proportional to the mass flux through each cell"""
    sm = st = 0.0
    for i in full:
        if abs(C[i][0] - xc) < 1e-4 and U[i][0] > 0:
            m = P_ABS * M_GAS / (8314 * T[i]) * U[i][0] * V[i]
            sm += m
            st += m * T[i]
    return st / sm - 273.15


res = {}
print("bundle   cells_x  dp, Pa  m, kg/s  dp66, Pa    Eu   T_in  T_out | first/last zone col | dT=Q/(m cp)  Q, MW")
for n, x0, x1 in g.BUNDLES:
    xs = sorted({round(C[i][0], 5) for i in band})
    inside = [x for x in xs if x0 < x < x1]
    xu = max(x for x in xs if x < x0)
    xd = min(x for x in xs if x > x1)
    dp = layer_mean(xu) - layer_mean(xd)
    m = summ["through_pct"][n] / 100 * MDOT
    dp66 = dp * (66.0 / m) ** 2
    z = ZN[n]
    Tz = sum(T[i] * V[i] for i in z) / sum(V[i] for i in z)
    rho = P_ABS * M_GAS / (8314 * Tz)
    G = m / (0.62 * g.W * g.BUNDLE_DEPTH)
    eu = dp / (NROW.get(n, 12) * G * G / (2 * rho))
    Ti, To = layer_T(xu), layer_T(xd)
    q = summ.get("Q_MW", {}).get(n)
    Ti_z, To_z = layer_T(inside[0]), layer_T(inside[-1])
    CP = float(info["CP"])
    dT_q = (q or 0) * 1e6 / (m * CP)
    res[n] = dict(stage=STAGE[n], dp_Pa=dp, m_kg_s=m, dp66_Pa=dp66, Eu=eu, rho=rho, T_in=Ti, T_out=To, T_in_zone=Ti_z, T_out_zone=To_z, dT_from_Q=dT_q, Q_MW=q, cells_x=len(inside), x_up=xu, x_dn=xd)
    print(f"{STAGE[n]:8s} {len(inside):6d} {dp:7.1f} {m:7.1f} {dp66:8.1f} {eu:6.3f} {Ti:6.1f} {To:6.1f} | {Ti_z:6.1f} {To_z:6.1f} | {dT_q:6.1f} {q:6.2f}")
(case / "bundle_dp.json").write_text(json.dumps(res, indent=1))
