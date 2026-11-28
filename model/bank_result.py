"""Summary of resolved tube-bank cases (model/make_bank_of14.py): pressure drop from the tube force and
from the inlet pressure, Euler number per row on u_max, compared with Gaddis (VDI) and the model value.

    python model/bank_result.py <case> [<case> ...] [--avg 0.5]   (average over the last fraction of the run)
"""
import argparse
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "docs" / "audit"))
from bundle_dp import xi_inline  # noqa: E402  (Gaddis, in-line)

ap = argparse.ArgumentParser()
ap.add_argument("cases", nargs="+")
ap.add_argument("--avg", type=float, default=0.5, help="average over this last fraction of the time/iterations")
a = ap.parse_args()
NUM = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")
EU_MODEL = {"SH": 0.159, "EVAP": 0.18}
PITCH = {"SH": [0.06, 0.06, 0.10] * 3 + [0.06, 0.06], "EVAP": [0.088] * 3}


def series(path, col):
    t, v = [], []
    for line in Path(path).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        n = [float(x) for x in NUM.findall(line)]
        if len(n) > col:
            t.append(n[0])
            v.append(n[col])
    return t, v


def last_avg(t, v, frac):
    if not t:
        return float("nan"), float("nan")
    t0 = t[-1] - frac * (t[-1] - t[0])
    sel = [x for ti, x in zip(t, v) if ti >= t0]
    m = sum(sel) / len(sel)
    sd = math.sqrt(sum((x - m) ** 2 for x in sel) / len(sel))
    return m, sd


def latest(case, name):
    fs = sorted((Path(case) / "postProcessing" / name).glob("*/*.dat"), key=lambda p: float(p.parent.name))
    return fs


print(f"{'case':28s} {'U0':>4s} {'dep':>4s} {'Re':>6s} {'dp_force':>9s} {'+-':>5s} {'dp_inlet':>9s} "
      f"{'Eu_cfd':>7s} {'Eu_Gaddis':>9s} {'Eu_model':>8s} {'cfd/Gad':>7s}")
for c in a.cases:
    if not (Path(c) / "postProcessing").is_dir():
        continue
    info = dict(l.split(None, 1) for l in (Path(c) / "case_info.txt").read_text().splitlines())
    rho, nu, D, S1 = (float(info[k]) for k in ("rho", "nu", "D", "S1"))
    U0, A, nt, b = float(info["U0"]), float(info["A_channel"]), int(info["ntubes"]), info["bundle"]
    umax = U0 / (1 - D / S1)
    Re = umax * D / nu
    # forces.dat: time ((Fp) (Fv)) ... -> numbers: t, Fpx, Fpy, Fpz, Fvx, ...
    ff = latest(c, "forces")
    t, fx = [], []
    for f in ff:
        tt, px = series(f, 1)
        _, vx = series(f, 4)
        t += tt
        fx += [p + v for p, v in zip(px, vx)]
    dpf, sdf = last_avg(t, [x / A for x in fx], a.avg)
    t2, pin = [], []
    for f in latest(c, "pin"):
        tt, pp = series(f, 1)
        t2 += tt
        pin += [p * rho for p in pp]
    dpi, _ = last_avg(t2, pin, a.avg)
    q = rho * umax ** 2 / 2
    eu = dpf / (nt * q)
    pit = PITCH[b]
    bs = [sum(pit) / len(pit)] + pit
    eu_g = sum(xi_inline(S1 / D, max(x, 1.05 * D) / D, Re, nt) for x in bs) / nt
    print(f"{Path(c).name:28s} {U0:4.1f} {float(info['deposit_mm']):4.0f} {Re:6.0f} {dpf:9.2f} {sdf:5.2f} {dpi:9.2f} "
          f"{eu:7.3f} {eu_g:9.3f} {EU_MODEL[b]:8.3f} {eu / eu_g:7.2f}")
