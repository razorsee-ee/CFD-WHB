"""Review: is the WHB 'too dirty' (R ~0.05) or is the bundle pressure drop underestimated (more bypass)?
And what would 2500 m2 of SH with the best partitions give?

No OpenFOAM. 1-D stage chain (audit_lib.py: CoolProp gas/steam, Zukauskas + WSGG/dust radiation, steam htc),
gas through-shares phi(dp_fac) extrapolated from the CFD runs (0.15 m: bypass15 v0/v5/v6, cal15 c0/c1),
literature pressure drop of the grouped in-line bank (Gaddis / VDI L1.4; normative/Idelchik from memory).

    ~/venvs/cfd/bin/python docs/audit/review_dp_fouling.py
"""
import math
import os
import sys

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import audit_lib as L  # noqa: E402
from bundle_literature import eu_gaddis, zeta0_norm  # noqa: E402

ORDER = ["IIIb", "IIIa", "II", "I"]                     # gas order
M_ST = {"I": 15.92, "II": 15.96, "IIIa": 16.01, "IIIb": 16.10}
A1 = L.area("I")                                       # 442 m2 per SH stage
T0 = 706.0                                             # gas before SH IIIb (CFD; DCS 702)
WALL_K = 3.1                                           # boiler walls, K per stage (CFD)
DCS_T = {"I": (251, 291), "II": (290, 343), "IIIa": (341, 395), "IIIb": (394, 441)}
DCS_GAS_AFTER = {"IIIb": 681, "IIIa": 655, "II": 621, "I": 618}
QD = sum(M_ST[s] * (L.hst(b) - L.hst(a)) for s, (a, b) in DCS_T.items()) / 1e6
QD_ST = {s: M_ST[s] * (L.hst(b) - L.hst(a)) / 1e6 for s, (a, b) in DCS_T.items()}

# ---------------------------------------------------------------- CFD through-shares (0.15 m)
PHI = {  # IIIb, IIIa, II, I
    "v0_dp1": (0.90, 0.66, 0.56, 0.67),     # bypass15 v0 / cal15 c0
    "v0_dp2": (0.80, 0.49, 0.38, 0.55),     # cal15 c1_dp2
    "v5_dp1": (0.91, 0.81, 0.80, 0.89),     # partitions, 0.5 m gap at the bottom
    "v6_dp1": (0.91, 0.82, 0.82, 0.90),     # sealed partitions
}
# odds = (1 - phi)/phi grows ~ fac^n; n per stage from v0 at dp x1 and x2
N_EXP = [math.log(((1 - b) / b) / ((1 - a) / a)) / math.log(2) for a, b in zip(PHI["v0_dp1"], PHI["v0_dp2"])]


TREND = {"mode": "cfd"}


def phi_at(base, fac):
    """Through-shares at bundle dp factor fac (relative to the clean-correlation dp), from the CFD base at x1.
    mode 'cfd': odds ~ fac^n with the CFD exponents (n ~ 1) at all fac (most favourable to bypass);
    mode 'parallel': CFD exponents up to fac 2, then odds ~ fac^0.5 (two parallel quadratic resistances)."""
    out = {}
    for s, p, n in zip(ORDER, PHI[base], N_EXP):
        if TREND["mode"] == "cfd" or fac <= 2:
            odds = (1 - p) / p * fac ** n
        else:
            odds = (1 - p) / p * 2 ** n * (fac / 2) ** 0.5
        out[s] = 1 / (1 + odds)
    return out


FMAX = 42.0


def fac_for_R(Rt):
    return brentq(lambda fac: fit_R(phi_at("v0_dp1", fac)) - Rt, 1, FMAX)


# ---------------------------------------------------------------- 1-D chain
def chain(R, phi, af=1.0, T0=T0, detail=False):
    """Gas IIIb -> I, steam counter-current, bypass mixes with bundle gas in the gaps (full mixing).
    af - area factor per stage (extra area as extra depth at the same frontal velocity)."""
    mdot = L.MDOT
    Tsm = {"I": 271, "II": 317, "IIIa": 368, "IIIb": 418}
    for _ in range(80):
        Tg = T0
        Q, Tb, Tmix, Ub = {}, {}, {}, {}
        for s in ORDER:
            ph = phi[s]
            Cb = ph * mdot * L.cpeff
            u0 = ph * mdot / L.gas_props(Tg + 273.15)["rho"] / L.A_FRONT
            hc = L.h_zuk(u0, Tg + 273.15, 12)[0]
            hs = L.h_steam(Tsm[s], M_ST[s])[0]
            Ts = Tsm[s] + 100
            for _ in range(20):
                hr = L.h_rad(Tg + 273.15, Ts + 273.15, s)
                Uo = 1 / (1 / (hc + hr) + R + 1 / hs)
                Ts = Tsm[s] + Uo * (Tg - Tsm[s]) * (R + 1 / hs)
            UA = Uo * A1 * af
            Tout_b = Tsm[s] + (Tg - Tsm[s]) * math.exp(-UA / Cb)
            Q[s] = Cb * (Tg - Tout_b)
            Tb[s], Ub[s] = Tout_b, Uo
            Tg = ph * Tout_b + (1 - ph) * Tg - WALL_K
            Tmix[s] = Tg
        h = L.hst(251.0)
        Tin, Tout = {}, {}
        for s in reversed(ORDER):
            if s == "II":
                h = (15.92 * h + 0.04 * 1087e3) / 15.96
            if s == "IIIa":
                h = (15.96 * h + 0.05 * 1087e3) / 16.01
            if s == "IIIb":
                h = (16.01 * h + 0.09 * 1087e3) / 16.10
            Tin[s] = L.Tst(h)
            h += Q[s] / M_ST[s]
            Tout[s] = L.Tst(h)
        new = {s: 0.5 * (Tin[s] + Tout[s]) for s in ORDER}
        if max(abs(new[s] - Tsm[s]) for s in ORDER) < 0.05:
            break
        Tsm = {s: 0.5 * (Tsm[s] + new[s]) for s in ORDER}
    hfin = (16.10 * h + 0.07 * 1087e3) / 16.17
    res = dict(Q=sum(Q.values()) / 1e6, steam=L.Tst(hfin), gas=Tg)
    if detail:
        res.update(Qs={s: Q[s] / 1e6 for s in ORDER}, Tst_out=Tout, Tb=Tb, Tmix=Tmix, U=Ub)
    return res


def fit_R(phi, af=1.0, target=QD):
    return brentq(lambda R: chain(R, phi, af)["Q"] - target, 1e-4, 0.3)


# ---------------------------------------------------------------- bundle dp (literature)
D0, S1 = 0.038, 0.100
SH_P = [0.060, 0.060, 0.100] * 3 + [0.060, 0.060]


def rho_g(Tc):
    return 111800 * 28 / (8314 * (Tc + 273.15))


def eu_rows(d, pitches, Re, fn):
    ahead = [sum(pitches) / len(pitches)] + list(pitches)
    return [fn(S1 / d, max(p, 1.05 * d) / d, Re) for p in ahead]


def bundle_dp(d, u0, Tc, method):
    """dp of one SH bundle (12 tubes) for an effective outer diameter d (deposit included)."""
    sig = 1 - d / S1
    um = u0 / sig
    Re = um * d * rho_g(Tc) / 3.89e-5
    q = rho_g(Tc) * um ** 2 / 2
    if method == "model":
        return 12 * 0.159 * rho_g(Tc) * (u0 / 0.62) ** 2 / 2       # model, clean geometry only
    if method == "gaddis":
        return sum(eu_rows(d, SH_P, Re, lambda a, b, R: eu_gaddis(a, b, R, 12))) * q
    if method == "gaddis_groups":
        # 4 short bundles of 3 rows each: Gaddis with n = 3 (inlet/outlet term per group)
        e = 0.0
        for g in range(4):
            pit = [0.060, 0.060]
            e += sum(eu_rows(d, pit, Re, lambda a, b, R: eu_gaddis(a, b, R, 3)))
        return e * q
    if method == "norm":
        return sum(eu_rows(d, SH_P, Re, lambda a, b, R: zeta0_norm(a, b, R))) * q
    raise ValueError(method)


def bridged_dp(d, u0, Tc):
    """Triplet bridged into one body (width d, length 0.12 + d): per group a contraction + expansion
    (Borda-Carnot) on the lane velocity plus channel friction; 4 groups in series."""
    sig = 1 - d / S1
    um = u0 / sig
    gap = S1 - d
    k = 0.5 * (1 - sig) + (1 - sig) ** 2 + 4 * 0.008 * (0.12 + d) / (2 * gap)
    return 4 * k * rho_g(Tc) * um ** 2 / 2


if __name__ == "__main__":
    P = print
    P(f"DCS SH heat (CoolProp, 40.5 bar): {QD:.2f} MW; by stage I/II/IIIa/IIIb "
      + "/".join(f"{QD_ST[s]:.2f}" for s in ("I", "II", "IIIa", "IIIb")))
    P(f"odds exponents n (IIIb/IIIa/II/I) from CFD v0 dp x1 -> x2: " + "/".join(f"{n:.2f}" for n in N_EXP))

    # ------------------------------------------------ 1. literature dp
    P("\n1. SH bundle dp at u0 5 m/s, 670 C (Pa per bundle; Eu per row on u_max in brackets)")
    u0, Tc = 5.0, 670
    base = bundle_dp(D0, u0, Tc, "model")
    P(f"  model (Eu 0.159, clean): {base:.1f} Pa")
    for delta in (0, 2, 4, 6, 8, 10, 12):
        d = D0 + 2 * delta / 1000
        sig = 1 - d / S1
        q = rho_g(Tc) * (u0 / sig) ** 2 / 2
        row = [bundle_dp(d, u0, Tc, m) for m in ("gaddis", "gaddis_groups", "norm")]
        br = bridged_dp(d, u0, Tc)
        P(f"  deposit {delta:2d} mm (d {d * 1000:.0f}, sigma {sig:.2f}): Gaddis {row[0]:6.1f} ({row[0] / q / 12:.3f})"
          f"  Gaddis 4x3 groups {row[1]:6.1f} ({row[1] / q / 12:.3f})  norm[mem] {row[2]:6.1f} ({row[2] / q / 12:.3f})"
          f"  bridged triplets {br:6.1f}  | x model: {row[0] / base:.2f} / {row[1] / base:.2f} / {row[2] / base:.2f}"
          f" / {br / base:.2f}")
    for dl in (15, 20):
        d = D0 + 2 * dl / 1000
        P(f"  bridged + {dl} mm lateral growth (sigma {1 - d / S1:.2f}): {bridged_dp(d, u0, Tc):.0f} Pa,"
          f" x{bridged_dp(d, u0, Tc) / base:.1f}")

    # ------------------------------------------------ 2. hypothesis test
    P("\n2. dp factor -> shares -> R fitting DCS SH heat (1-D, full mixing in the gaps)")
    P("  fac | shares IIIb/IIIa/II/I | R fit | Q I/II/IIIa/IIIb, MW | steam after I/II/IIIa, out | gas after IIIb/IIIa/II/I"
      " (mixed) | bundle exit IIIb/IIIa/II/I | U")
    P(f"  DCS |  | | " + "/".join(f"{QD_ST[s]:.2f}" for s in ("I", "II", "IIIa", "IIIb")) + " | 291/343/395, 441 | "
      + "/".join(str(DCS_GAS_AFTER[s]) for s in ORDER))
    rows2 = []
    for fac in (1, 1.5, 2, 3, 4, 6, 10, 20, 40):
        ph = phi_at("v0_dp1", fac)
        R = fit_R(ph)
        r = chain(R, ph, detail=True)
        rows2.append((fac, ph, R, r))
        P(f"  {fac:4g} | " + "/".join(f"{ph[s]:.2f}" for s in ORDER) + f" | {R:.4f} | "
          + "/".join(f"{r['Qs'][s]:.2f}" for s in ("I", "II", "IIIa", "IIIb")) + " | "
          + "/".join(f"{r['Tst_out'][s]:.0f}" for s in ("I", "II", "IIIa")) + f", {r['steam']:.0f} | "
          + "/".join(f"{r['Tmix'][s]:.0f}" for s in ORDER) + " | "
          + "/".join(f"{r['Tb'][s]:.0f}" for s in ORDER) + f" | {r['U']['II']:.1f}")
    # what fac gives R = 0.02 / 0.01
    for Rt in (0.04, 0.03, 0.02, 0.015):
        try:
            f = fac_for_R(Rt)
            ph = phi_at("v0_dp1", f)
            r = chain(Rt, ph, detail=True)
            P(f"  R {Rt}: needs dp factor ~{f:.0f}, shares " + "/".join(f"{ph[s]:.2f}" for s in ORDER)
              + ", Q I/II/IIIa/IIIb " + "/".join(f"{r['Qs'][s]:.2f}" for s in ("I", "II", "IIIa", "IIIb")))
        except ValueError:
            P(f"  R {Rt}: not reachable (fac <= {FMAX:g}: beyond that even R = 0 cannot give the DCS heat)")
    P("  stage-heat misfit vs DCS (rms, MW) by fac: " + ", ".join(
        f"{fac:g}: {math.sqrt(np.mean([(r['Qs'][s] - QD_ST[s]) ** 2 for s in ORDER])):.2f}" for fac, ph, R, r in rows2))
    TREND["mode"] = "parallel"
    P("  parallel-path trend beyond x2 (odds ~ fac^0.5):")
    for fac in (3, 4, 6, 10, 20, 40):
        ph = phi_at("v0_dp1", fac)
        try:
            R = fit_R(ph)
        except ValueError:
            R = float("nan")
        P(f"   fac {fac:3g}: shares " + "/".join(f"{ph[s]:.2f}" for s in ORDER) + f", R fit {R:.4f}")
    TREND["mode"] = "cfd"

    # boiler dp estimate: sum of bundle dp at the through-velocity (bypass path dp is then the same by definition)
    P("\n  bundle dp per stage at the through-velocity (u_front ~ all gas at 680 C):")
    u_front = L.MDOT / rho_g(680) / L.A_FRONT
    for fac, ph, R, r in rows2:
        dps = [fac * bundle_dp(D0, ph[s] * u_front, 680, "model") for s in ORDER]
        P(f"   fac {fac:4g}: dp IIIb/IIIa/II/I " + "/".join(f"{x:.0f}" for x in dps) + f" Pa, sum {sum(dps):.0f} Pa")
    P(f"   (u_front {u_front:.2f} m/s; CFD boiler dp: 126 Pa at x1, 187 Pa at x2)")

    # ------------------------------------------------ 3. 2500 m2 + partitions
    P("\n3. 2500 m2 SH (x%.3f per stage, extra depth -> bundle dp also x%.3f) with partitions" % (2500 / 1766, 2500 / 1766))
    af = 2500 / (4 * A1)
    base_now = chain(fit_R(phi_at("v0_dp1", 1)), phi_at("v0_dp1", 1))
    off = 618 - base_now["gas"]
    P(f"  1-D offset: base gives gas {base_now['gas']:.0f} C vs DCS 618 -> add {off:+.1f} K to gas outlet")
    scen = [("calibration, dp x1", 1.0, None), ("calibration, dp x2", 2.0, None),
            ("hypothesis: R 0.03, dp to match DCS", None, 0.03), ("hypothesis: R 0.02, dp to match DCS", None, 0.02),
            ("normative clean R 0.01, dp x1", 1.0, 0.01), ("normative R 0.01, dp x1.3", 1.3, 0.01)]
    P("  scenario | R | fac | layout | shares | SH MW | steam (no spray) | gas out (DCS-corr.)")
    for lab, fac, R in scen:
        if R is None:
            R = fit_R(phi_at("v0_dp1", fac))
        elif fac is None:
            fac = fac_for_R(R)
        layouts = [("now 1766, no partitions", "v0_dp1", 1.0, fac)]
        if lab.startswith("normative"):
            layouts[0] = ("1766 cleaned, no partitions", "v0_dp1", 1.0, fac)
        layouts += [("2500, no partitions", "v0_dp1", af, fac * af), ("2500 + partitions gap 0.5 m (v5)", "v5_dp1", af, fac * af),
                    ("2500 + sealed partitions (v6)", "v6_dp1", af, fac * af)]
        for lname, b, a_, f_ in layouts:
            ph = phi_at(b, f_)
            r = chain(R, ph, af=a_)
            P(f"  {lab} | {R:.4f} | {fac:.3g} | {lname} | " + "/".join(f"{ph[s]:.2f}" for s in ORDER)
              + f" | {r['Q']:.2f} | {r['steam']:.0f} | {r['gas']:.0f} ({r['gas'] + off:.0f})")
