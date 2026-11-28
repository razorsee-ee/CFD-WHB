"""Literature cross-check of the tube-bundle porous-zone model (make_case_of14.py, htc_table / h_rad / fx, fy, fz).

Geometry: vertical tubes d 38, in-line, s1 = 100 across the gas (46 columns, W 4.666 m, 6.7 m in gas).
SH: 12 tubes along the flow = 4 triplets, pitch 60 inside a triplet, 100 between triplets (L 0.78 m).
EVAP: 4 tubes, pitch 88 (L 0.264 m).

Heat transfer (outer bare-tube area, gas side convection only), Re on u_max = u0 / (1 - d/s1):
  M  model: Zukauskas 0.27 Re^0.63 Pr^0.36, x0.90 for EVAP (as in make_case_of14.py)
  Z  Zukauskas 1972 + row correction C2 (Incropera & DeWitt, 6th ed., Eq. 7.64, Tables 7.7, 7.8)
  G  Grimison 1937, in-line constants (Incropera & DeWitt, 6th ed., Eq. 7.58-7.59, Tables 7.5, 7.6),
     interpolated in (S_T/D, S_L/D); triplet: tube 1 of each triplet with S_L = 100, tubes 2-3 with S_L = 60
  V  VDI Heat Atlas (2010) G7, Gnielinski: Nu_l,0 single row, f_A in-line arrangement factor, row correction
  N  Russian normative method (Teplovoy raschet kotel'nykh agregatov, normativnyi metod, 1973 / 1998):
     Nu = 0.2 C_z C_s Re^0.65 Pr^0.33, C_s = [1 + (2 sigma1 - 3)(1 - sigma2/2)^3]^-2 (sigma2 < 2), C_z rows
     -- formula from memory, not verified against the book here.
Pressure drop per row Eu (on u_max): Gaddis (VDI L1.4) and normative hydraulic method (1978) zeta0 (memory).

    python3 docs/audit/bundle_literature.py
"""
import math

import numpy as np

D, S1, W, HB = 0.038, 0.100, 4.666, 6.7
P_ABS, M_GAS = 111800.0, 28.0
MU, K_GAS, PR = 3.89e-5, 0.067, 0.76          # model values at ~650 C (thermal_audit: CoolProp mixture)
SIG = 1 - D / S1

SH_PITCH = [0.060, 0.060, 0.100] * 3 + [0.060, 0.060]   # pitch to the next tube, 12 tubes
EV_PITCH = [0.088] * 3


def rho(T_c):
    return P_ABS * M_GAS / (8314.0 * (T_c + 273.15))


def re_max(u0, T_c):
    return u0 / SIG * D * rho(T_c) / MU


# ------------------------------------------------------------------ heat transfer
def nu_model(Re, n):
    return 0.27 * Re ** 0.63 * PR ** 0.36 * (0.90 if n == 4 else 1.0)


C2_ZUK = {1: 0.70, 2: 0.80, 3: 0.86, 4: 0.90, 5: 0.92, 7: 0.95, 10: 0.97, 13: 0.98, 16: 0.99, 20: 1.0}


def c2(n, table):
    k = sorted(table)
    return float(np.interp(n, k, [table[i] for i in k]))


def nu_zuk(Re, n):
    return c2(n, C2_ZUK) * 0.27 * Re ** 0.63 * PR ** 0.36


# Grimison in-line: rows S_L/D, columns S_T/D -> (C1, m); Nu = 1.13 C1 Re^m Pr^(1/3)
GR_SL = [1.25, 1.5, 2.0, 3.0]
GR_ST = [1.25, 1.5, 2.0, 3.0]
GR = [[(0.348, 0.592), (0.275, 0.608), (0.100, 0.704), (0.0633, 0.752)],
      [(0.367, 0.586), (0.250, 0.620), (0.101, 0.702), (0.0678, 0.744)],
      [(0.418, 0.570), (0.299, 0.602), (0.229, 0.632), (0.198, 0.648)],
      [(0.290, 0.601), (0.357, 0.584), (0.374, 0.581), (0.286, 0.608)]]
C2_GR = {1: 0.64, 2: 0.80, 3: 0.87, 4: 0.90, 5: 0.92, 6: 0.94, 7: 0.96, 8: 0.98, 9: 0.99, 10: 1.0}


def nu_grim_uniform(Re, st, sl):
    """Bilinear interpolation of Nu (not of C, m) in the Grimison table, uniform bank >= 10 rows."""
    nu = np.array([[1.13 * c * Re ** m * PR ** (1 / 3) for c, m in row] for row in GR])
    col = [float(np.interp(st, GR_ST, nu[i])) for i in range(4)]
    return float(np.interp(sl, GR_SL, col))


def nu_grim(Re, pitches):
    """Tube-by-tube: each tube takes the uniform-bank Nu of the pitch to the tube ahead of it
    (the first tube: mean pitch), times the Grimison row correction for the number of rows."""
    n = len(pitches) + 1
    ahead = [sum(pitches) / len(pitches)] + list(pitches)
    nus = [nu_grim_uniform(Re, S1 / D, p / D) for p in ahead]
    return c2(n, C2_GR) * sum(nus) / n


def nu_vdi(u0, T_c, pitches):
    """VDI Heat Atlas G7 (Gnielinski): Re on u0/psi and l = pi d / 2."""
    a = S1 / D
    psi = 1 - math.pi / (4 * a)
    l = math.pi * D / 2
    Re = u0 * l * rho(T_c) / (psi * MU)
    nl = 0.664 * Re ** 0.5 * PR ** (1 / 3)
    nt = 0.037 * Re ** 0.8 * PR / (1 + 2.443 * Re ** -0.1 * (PR ** (2 / 3) - 1))
    nu0 = 0.3 + math.hypot(nl, nt)

    def fa(b):
        return 1 + 0.7 * (b / a - 0.3) / (psi ** 1.5 * (b / a + 0.7) ** 2)

    n = len(pitches) + 1
    # first tube of the bundle ~ single row; every other tube: f_A of the pitch to the tube ahead
    facs = [1.0] + [fa(p / D) for p in pitches]
    f_mean = sum(facs) / n
    if n >= 10:
        f_mean = sum(fa(p / D) for p in pitches) / len(pitches)     # VDI: n >= 10 -> f_A alone
    h = f_mean * nu0 * K_GAS / l
    return h * D / K_GAS                                              # as Nu on d


def nu_norm(Re, pitches):
    s1 = S1 / D
    n = len(pitches) + 1
    cz = 1.0 if n >= 10 else 0.91 + 0.0125 * (n - 2)

    def cs(s2):
        return 1.0 if (s2 >= 2 or s1 <= 1.5) else (1 + (2 * s1 - 3) * (1 - s2 / 2) ** 3) ** -2

    ahead = [sum(pitches) / len(pitches)] + list(pitches)
    c_s = sum(cs(p / D) for p in ahead) / n
    return 0.2 * cz * c_s * Re ** 0.65 * PR ** 0.33


# ------------------------------------------------------------------ pressure drop per row (on u_max)
def eu_gaddis(a, b, Re, n):
    f_lam = 280 * math.pi * ((b ** 0.5 - 0.6) ** 2 + 0.75) / ((4 * a * b - math.pi) * a ** 1.6)
    f_turb = ((0.22 + 1.2 * (1 - 0.94 / b) ** 0.6 / (a - 0.85) ** 1.3) * 10 ** (0.47 * (b / a - 1.5))
              + 0.03 * (a - 1) * (b - 1))
    f_n = (1 / a ** 2) * (1 / n - 0.1) if n < 10 else 0.0
    return f_lam / Re + (f_turb / Re ** (0.1 * b / a) + f_n) * (1 - math.exp(-(Re + 1000) / 2000))


def zeta0_norm(s1, s2, Re):
    """Normative hydraulic method (1978) / Idelchik, in-line smooth-tube bank, per row on the narrow-section
    velocity. From memory (continuity at psi = 1 checks)."""
    psi = (s1 - 1) / (s2 - 1)
    if s1 <= s2:
        return 2 * (s1 - 1) ** -0.5 * Re ** -0.2
    if psi <= 8:
        return 0.38 * (s1 - 1) ** -0.5 * (psi - 0.94) ** -0.59 * Re ** (-0.2 / psi ** 2)
    return 0.118 * (s1 - 1) ** -0.5


def bundle_eu(pitches, Re, fn):
    n = len(pitches) + 1
    ahead = [sum(pitches) / len(pitches)] + list(pitches)
    return sum(fn(p / D) for p in ahead) / n


# ------------------------------------------------------------------ radiation helpers
def beam_model(s2):
    return 1.08 * (S1 * s2 - math.pi * D ** 2 / 4) / D


def beam_norm(s2):
    return 0.9 * D * (4 / math.pi * (S1 / D) * (s2 / D) - 1)


if __name__ == "__main__":
    print("1. Convective htc, W/(m2 K), outer bare area (gas only; no radiation, no deposit)")
    print(f"{'bundle':5s} {'T':>4s} {'u0':>3s} {'Re':>5s} | {'model':>6s} {'Zuk+C2':>6s} {'Grim':>6s} "
          f"{'VDI':>6s} {'norm':>6s} | ratio to model: Z G V N")
    for name, p, T in (("SH", SH_PITCH, 670), ("EVAP", EV_PITCH, 740)):
        n = len(p) + 1
        for u0 in (3, 5, 7):
            Re = re_max(u0, T)
            h = [nu_model(Re, n), nu_zuk(Re, n), nu_grim(Re, p), nu_vdi(u0, T, p), nu_norm(Re, p)]
            h = [x * K_GAS / D for x in h]
            r = " ".join(f"{x / h[0]:.2f}" for x in h[1:])
            print(f"{name:5s} {T:4d} {u0:3d} {Re:5.0f} | " + " ".join(f"{x:6.1f}" for x in h) + f" | {r}")
    Re = re_max(5, 670)
    print("  SH uniform-pitch comparison at u0 5 (Grimison / VDI / norm):")
    for s2 in (0.060, 0.065, 0.100):
        pp = [s2] * 11
        print(f"    s2 {s2 * 1000:.0f} mm: {nu_grim(Re, pp) * K_GAS / D:5.1f} {nu_vdi(5, 670, pp) * K_GAS / D:5.1f}"
              f" {nu_norm(Re, pp) * K_GAS / D:5.1f}")

    print("\n2. Normative fouling psi -> equivalent R (k = psi k0, R = (1/psi - 1)/k0)")
    hs = 600.0 * (16.0 / 13.9) ** 0.8
    for hc, hr in ((80, 25), (65, 25)):
        k0 = 1 / (1 / (hc + hr) + 1 / hs)
        out = " ".join(f"psi {ps:.2f}: R {(1 / ps - 1) / k0:.4f}" for ps in (0.5, 0.6, 0.65))
        print(f"  h_conv {hc} + h_rad {hr}, h_steam {hs:.0f}: k0 {k0:.1f} | {out}")
        for U in (14, 16):
            print(f"     plant U {U}: psi_eff {U / k0:.2f}, R {1 / U - 1 / k0:.4f}")
    k0 = 1 / (1 / 105 + 1 / hs)
    for R in (0.05,):
        print(f"  model R {R} -> U {1 / (1 / k0 + R):.1f}, psi_eff {1 / (1 / k0 + R) / k0:.2f}")

    print("\n3. Eu per row on u_max (clean)")
    for name, p, T, eum in (("SH", SH_PITCH, 670, 0.159), ("EVAP", EV_PITCH, 740, 0.18)):
        n = len(p) + 1
        for u0 in (3, 5, 7):
            Re = re_max(u0, T)
            eg = bundle_eu(p, Re, lambda b: eu_gaddis(S1 / D, b, Re, n))
            en = bundle_eu(p, Re, lambda b: zeta0_norm(S1 / D, b, Re))
            print(f"  {name:4s} u0 {u0} Re {Re:5.0f}: model {eum:.3f}  Gaddis {eg:.3f}  normative {en:.3f}")
    Re = re_max(5, 670)
    for b in (0.060, 0.100):
        print(f"    one row with pitch {b * 1000:.0f}: Gaddis {eu_gaddis(S1 / D, b / D, Re, 12):.3f}"
              f"  normative {zeta0_norm(S1 / D, b / D, Re):.3f}")

    print("\n4. Porous coefficients")
    for name, p, eum in (("SH", SH_PITCH, 0.159), ("EVAP", EV_PITCH, 0.18)):
        L = 0.78 if name == "SH" else 0.264
        nt = len(p) + 1
        fx = nt * eum / (L * SIG ** 2)
        s2m = L / nt
        sig_y = 1 - D / s2m
        fy = (1 / S1) * 0.3 / sig_y ** 2
        # y-flow: tubes in rows every s1 along y; lanes between neighbouring tubes along x (gaps 22/22/62 SH)
        gaps = [q - D for q in p]
        sig_lane = sum(gaps) / L
        Re_y = 1.0 / sig_lane * D * rho(670) / MU
        eu_y = np.mean([eu_gaddis(q / D, S1 / D, max(Re_y, 300), 46) for q in p])
        fy_lit = (1 / S1) * eu_y / sig_lane ** 2
        eps = 1 - math.pi * D ** 2 / 4 / (S1 * s2m)
        dh = 4 * (S1 * s2m - math.pi * D ** 2 / 4) / (math.pi * D)
        Re_z = 1.0 / eps * dh * rho(670) / MU
        lam = max(64 / Re_z, 0.316 * Re_z ** -0.25)
        fz_lit = lam / (dh * eps ** 2)
        Av = 46 * nt * math.pi * D / (L * W)
        print(f"  {name}: fx {fx:.2f} 1/m; fy model {fy:.1f} vs lanes (Gaddis, sigma {sig_lane:.2f}, Eu {eu_y:.2f}) "
              f"{fy_lit:.1f}; fz model 0.5 vs axial friction {fz_lit:.2f} (Dh {dh:.3f} m, eps {eps:.2f}); Av {Av:.2f} 1/m")

    print("\n5. Radiation: mean beam length, m")
    for name, s2 in (("SH mean", 0.065), ("SH in group", 0.060), ("EVAP", 0.088)):
        print(f"  {name:12s} s2 {s2 * 1000:.0f}: model {beam_model(s2):.3f}  normative 0.9d(4/pi s1 s2/d^2 - 1) "
              f"{beam_norm(s2):.3f}")
    # cavity radiation of the 1.4-1.7 m gas gaps onto bundle faces
    sb = 5.67e-8
    face = W * HB
    print("  Cavity radiation onto one SH face (W 4.666 x 6.7 m = %.1f m2):" % face)
    for R, Ts_c in ((0.05, 632), (0.01, 520)):
        for eg in (0.5, 0.7):
            Tg = 680 + 273.15
            q = sb * eg * (Tg ** 4 - (Ts_c + 273.15) ** 4)
            print(f"    R {R}: deposit surface ~{Ts_c} C, eps_gap {eg}: incident net {q / 1e3:4.1f} kW/m2 "
                  f"-> 2 faces {2 * q * face / 1e6:.2f} MW (upper bound, before the surface heats up)")
    # how much of it reaches the steam: extra h on the first triplet on each side
    hs = 600.0 * (16 / 13.9) ** 0.8
    for R in (0.05, 0.01):
        A3 = 46 * 3 * math.pi * D * HB
        base = 1 / (1 / 105 + R + 1 / hs)
        q_face = sb * 0.6 * ((953.15) ** 4 - (905 if R == 0.05 else 793) ** 4) * face
        dh_ = q_face / A3 / (953.15 - (905 if R == 0.05 else 793))
        up = 1 / (1 / (105 + dh_) + R + 1 / hs)
        dQ = 2 * A3 * (up - base) * (680 - 340)
        print(f"    R {R}: extra h on the outer triplets {dh_:.0f} W/m2K, U {base:.1f} -> {up:.1f}, "
              f"extra heat to steam ~{dQ / 1e3:.0f} kW per bundle (2 faces)")
    for A in (0.3, 0.4, 0.5):
        f = 1 + A * (953.15 / 1000) ** 0.25 * (1.55 / 0.78) ** 0.07
        print(f"  normative gas-volume factor on alpha_rad, A {A}: x{f:.2f}")
