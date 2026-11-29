"""Pressure drop of the WHB in-line tube banks by handbook methods (no OpenFOAM).

Eu per row is referred to u_max = u0 / (1 - d/S1) and d:  Eu = dp / (n_rows * rho * u_max^2 / 2).

Methods
  G   Gaddis-Gnielinski, VDI Heat Atlas L1.4 (xi_inline from bundle_dp.py, blending 1-exp(-(Re+1000)/2000)).
  G1  same, blending as printed in Martin & Gnielinski 2000, eq. A6: 1-exp(1-(Re+1000)/2000) (typo check).
  I   Idelchik, Handbook of hydraulic resistance, 3rd ed. 1992, diagram 12-29 (= normative method
      "Aerodynamic design of boiler units", 1977, ref. [12-6]):
        zeta = psi * A * Re^m * z,  sbar = (S1-d)/(S2-d)
        S1 <= S2, 0.06 <= sbar <= 1 : A = 1.8 (S1/d-1)^-0.5,  m = -0.2
        S1 >  S2, 1 < sbar <= 8     : A = 0.38 (sbar-0.94)^-0.59 (S1/d-1)^-0.5,  m = -0.2/sbar^2
        8 < sbar <= 15              : A = 0.118 (S1/d-1)^-0.5, m = 0
      velocity in the narrowest section, Re = w d / nu, 3e3 < Re < 1e5. Fouled banks: zeta ~ 1.3 zeta.
  Z   Zukauskas (1972) charts as in Incropera Fig. 7.14: Eu = chi((a-1)/(b-1), Re) * f(Re, b),
      digitised splines from the ht package (zukauskas_inline_tck.json). f known for b 1.25..2.5 (clamped).

Row-by-row for the grouped SH bank: each tube gets its own longitudinal pitch to the tube upstream;
the 4 group-leading tubes see 100 mm (the first one: free inlet, taken as 100 mm), the other 8 see 60 mm.

    ~/venvs/cfd/bin/python docs/audit/bank_dp_handbooks.py
"""
import json
import math
import os
import sys

from scipy.interpolate import bisplev

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from bundle_dp import xi_inline, rho, MU  # noqa: E402  (Gaddis, gas density as in the model)

D = 0.038
S1 = 0.100
SIG = 1 - D / S1

with open(os.path.join(HERE, "zukauskas_inline_tck.json")) as fh:
    _tck = json.load(fh)
F_TCK = _tck["dP_inline_f_tck"]
CHI_TCK = _tck["dP_inline_correction_tck"]


def eu_gaddis(a, b, Re, n, variant="vdi"):
    if variant == "vdi":
        return xi_inline(a, b, Re, n)
    # Martin & Gnielinski (2000) eq. A6 as printed
    f_lam = 280 * math.pi * ((b ** 0.5 - 0.6) ** 2 + 0.75) / ((4 * a * b - math.pi) * a ** 1.6)
    f_turb = ((0.22 + 1.2 * (1 - 0.94 / b) ** 0.6 / (a - 0.85) ** 1.3) * 10 ** (0.47 * (b / a - 1.5))
              + 0.03 * (a - 1) * (b - 1))
    f_n = (1 / a ** 2) * (1 / n - 0.1) if n < 10 else 0.0
    return f_lam / Re + (f_turb / Re ** (0.1 * b / a) + f_n) * (1 - math.exp(1 - (Re + 1000) / 2000))


def eu_idelchik(a, b, Re):
    """Idelchik diagram 12-29, per row, psi = 1 (90 deg)."""
    sbar = (a - 1) / (b - 1)
    if a <= b:
        A, m = 1.8 * (a - 1) ** -0.5, -0.2
    elif sbar <= 8:
        A, m = 0.38 * (sbar - 0.94) ** -0.59 * (a - 1) ** -0.5, -0.2 / sbar ** 2
    else:
        A, m = 0.118 * (a - 1) ** -0.5, 0.0
    return A * Re ** m


def eu_zukauskas(a, b, Re):
    bb = min(max(b, 1.25), 2.5)
    R = min(max(Re, 1e3), 1e6)          # chi chart is for Re 1e3..1e6
    f = float(bisplev(Re, bb, F_TCK))
    chi = float(bisplev((a - 1) / (b - 1), R, CHI_TCK)) if abs(a - b) > 1e-9 else 1.0
    return chi * f, f, chi


def bank(method, pitches_b, a, Re, n):
    vals = []
    for b in pitches_b:
        if method == "G":
            vals.append(eu_gaddis(a, b, Re, n))
        elif method == "G1":
            vals.append(eu_gaddis(a, b, Re, n, "mg2000"))
        elif method == "I":
            vals.append(eu_idelchik(a, b, Re))
        elif method == "Z":
            vals.append(eu_zukauskas(a, b, Re)[0])
    return sum(vals) / len(vals)


A_ = S1 / D
SH_B = [100 / 38] * 4 + [60 / 38] * 8
SH_B_BDP = [sum([60, 60, 100] * 3 + [60, 60]) / 11 / 38] + [x / 38 for x in [60, 60, 100] * 3 + [60, 60]]
EV_B = [88 / 38] * 4
NAMES = {"G": "Gaddis VDI L1.4", "G1": "Gaddis, M&G2000 blend", "I": "Idelchik 12-29 / norm 1977",
         "Z": "Zukauskas (Incropera 7.14)"}


def props(T):
    r = rho(T)
    return r, MU / r


if __name__ == "__main__":
    # 0. check of the digitised Zukauskas charts against the ht doc example (161.147 Pa)
    eu0 = eu_zukauskas(0.0313 / 0.0164, 0.0313 / 0.0164, 13943.)[0]
    print(f"check Zukauskas square bank: dp = {7 * eu0 * 1.217 / 2 * 12.6 ** 2:.1f} Pa (ht doc: 161.1)")

    # 1. single-row Eu by pitch, SH conditions
    print("\nEu per row (u_max), a = 2.63, by longitudinal pitch b, Re = 1890/3150/4410/6300")
    for b in (60 / 38, 88 / 38, 100 / 38):
        row = []
        for u0 in (3, 5, 7, 10):
            r, nu = props(670)
            Re = u0 / SIG * D / nu
            z = eu_zukauskas(A_, b, Re)
            row.append(f"G {eu_gaddis(A_, b, Re, 12):.3f} I {eu_idelchik(A_, b, Re):.3f} "
                       f"Z {z[0]:.3f}(f {z[1]:.3f} chi {z[2]:.2f})")
        print(f" b {b:.2f} sbar {(A_ - 1) / (b - 1):.2f}: " + " | ".join(row))

    # 2. banks
    print("\nBank Eu (row-averaged) and dp; SH 670 C 12 rows (4x b2.63 + 8x b1.58), EVAP 740 C 4 rows b2.32")
    hdr = f"{'method':28s} {'u0':>3s} {'Re_SH':>6s} {'Eu_SH':>6s} {'dp_SH':>6s} {'Re_EV':>6s} {'Eu_EV':>6s} {'dp_EV':>6s} {'SH/G':>5s} {'EV/G':>5s}"
    print(hdr)
    res = {}
    for m in ("G", "G1", "I", "Z"):
        for u0 in (3, 5, 7, 10):
            um = u0 / SIG
            rs, nus = props(670)
            re_s = um * D / nus
            re_e = um * D / props(740)[1]
            es = bank(m, SH_B, A_, re_s, 12)
            ee = bank(m, EV_B, A_, re_e, 4)
            res[(m, u0)] = (es, ee)
            gs, ge = bank("G", SH_B, A_, re_s, 12), bank("G", EV_B, A_, re_e, 4)
            dps = 12 * es * rs * um ** 2 / 2
            dpe = 4 * ee * rho(740) * um ** 2 / 2
            print(f"{NAMES[m]:28s} {u0:3d} {re_s:6.0f} {es:6.3f} {dps:6.1f} {re_e:6.0f} {ee:6.3f} {dpe:6.1f} "
                  f"{es / gs:5.2f} {ee / ge:5.2f}")
        print()

    # 3. SH variants: uniform pitches and bundle_dp convention
    print("SH 5 m/s variants (Eu): uniform b1.58 | uniform b1.87(mean) | uniform b2.63 | bundle_dp rows")
    rs, nus = props(670)
    Re = 5 / SIG * D / nus
    for m in ("G", "I", "Z"):
        v = [bank(m, [b] * 12, A_, Re, 12) for b in (60 / 38, 70.9 / 38, 100 / 38)]
        v.append(bank(m, SH_B_BDP, A_, Re, 12))
        print(f" {NAMES[m]:28s} " + "  ".join(f"{x:.3f}" for x in v))
    print(" Gaddis as 4 short banks of 3 rows (f_n for n=3, extrapolated below N=5): "
          f"{bank('G', [100 / 38] + [60 / 38] * 2, A_, Re, 3):.3f}")

    # 4. Jin/Shim check case: a 2.67, b 2.31, 4 rows, Re_g 15200. Experiment: C_D on u_g 0.80/0.32/0.47/0.48
    a, b, Re = 2.67, 2.31, 15200
    eu_exp = sum((0.80, 0.32, 0.47, 0.48)) / 4 / a      # Eu per row ~ C_D * d/S1 (form drag only)
    print(f"\nJin/Shim case a {a} b {b} Re {Re}: Eu from measured C_D (d/S1 * mean C_D) = {eu_exp:.3f}")
    print(f"  Gaddis {eu_gaddis(a, b, Re, 4):.3f}  Idelchik {eu_idelchik(a, b, Re):.3f}  "
          f"Zukauskas {eu_zukauskas(a, b, Re)[0]:.3f}")

    # 5. what is 2x Gaddis
    gs5 = bank("G", SH_B, A_, 5 / SIG * D / props(670)[1], 12)
    print(f"\nSH 5 m/s: Gaddis {gs5:.3f}, 2x Gaddis {2 * gs5:.3f}; model 0.159, CFD 0.188, calibrated ~0.32")
    print(f"Idelchik fouled (x1.3): {1.3 * res[('I', 5)][0]:.3f} = {1.3 * res[('I', 5)][0] / gs5:.2f} x Gaddis")
