"""Tables and figures for docs/audit/sponge_tests.md from the finished cases in $FOAM_RUN/sponge_tests.

    ~/venvs/cfd/bin/python summarize.py [RUN_DIR]
"""
import math
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import analyse as A  # noqa: E402

RUN = Path(sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser("~/OpenFOAM/ed-14/run/sponge_tests"))
IMG = Path(__file__).resolve().parents[1] / "img"
IMG.mkdir(exist_ok=True)


def res(name):
    p = RUN / name
    return A.analyse(p) if (p / "sponge.json").exists() else None


def q_analytic(table, u, tin=973.15, H=1.0):
    cfg = A.load(RUN / "v_R0_u2_c3")["cfg"]
    cfg["table"] = table
    rho = 111800 * 28 / (8314 * tin)
    G = rho * u * H * 0.1
    # velocity in the zone ~ u * (rho_in / rho_zone); use the outlet-density correction iteratively
    T = tin
    for _ in range(5):
        uz = u * T / tin
        ntu = float(A.htc(cfg, uz)) * cfg["Av"] * cfg["L"] * H * 0.1 / (G * cfg["cp"])
        Tout = cfg["Ta"] + (tin - cfg["Ta"]) * math.exp(-ntu)
        T = 0.5 * (tin + Tout)
    return G * cfg["cp"] * (tin - Tout)


if __name__ == "__main__":
    import json
    tabs = json.load(open(RUN / "v_R0_u2_c3" / "sponge.json"))["table"], \
        json.load(open(RUN / "v_R005_u2_c3" / "sponge.json"))["table"]
    # ---------------- T1/T2: velocity
    print("T1/T2: Q per 0.1 m2 frontal area, W; dp, Pa")
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    us = np.linspace(0.5, 12, 60)
    for (tname, tab), col in zip((("R0", tabs[0]), ("R005", tabs[1])), ("C0", "C1")):
        qa = [q_analytic(tab, u) / 1e3 * 10 for u in us]          # kW per m2 frontal
        ax[0].plot(us, qa, color=col, label=f"1-D analytic, {tname}")
        for cells, mk in ((3, "o"), (30, "s")):
            pts = []
            for u in (2, 4, 7, 10):
                r = res(f"v_{tname}_u{u}_c{cells}")
                if r:
                    pts.append((u, r["Q_fv_W"] / 1e3 * 10))
                    print(f"  {tname} u{u:>2} cells {cells:2d}: Q {r['Q_fv_W']:8.0f} (balance {r['Q_balance_W']:8.0f})"
                          f" analytic {r['Q_analytic_W']:8.0f} -> {r['Q_fv_W'] / r['Q_analytic_W'] - 1:+.1%};"
                          f" u_cell/u_flux {r['u_zone'] / r['u_flux']:.3f}; dp {r['dp_cfd']:.1f} vs"
                          f" {r['dp_expected']:.1f} -> {r['dp_cfd'] / r['dp_expected'] - 1:+.1%}")
            if pts:
                p = np.array(pts)
                ax[0].plot(p[:, 0], p[:, 1], mk, color=col, mfc="none" if cells == 30 else col,
                           label=f"CFD {tname}, {cells} cells in zone")
        t = np.array(tab)
        ax[1].plot(t[:, 0], t[:, 1], "-o", ms=3, color=col, label=f"htc table {tname}")
    ax[0].set_xlabel("superficial velocity u0, m/s")
    ax[0].set_ylabel("heat removed, kW per m2 of frontal area")
    ax[0].set_title("One SH sponge (0.78 m), gas 700 C, Ta 361 C")
    ax[0].legend(fontsize=7)
    ax[0].grid(alpha=.3)
    ax[1].set_xlim(0, 15)
    ax[1].set_xlabel("|U| in the cell, m/s")
    ax[1].set_ylabel("htc, W/(m2 K) (outer tube area)")
    ax[1].set_title("htc(|U|) tables (make_case_of14, SH2)")
    ax[1].legend(fontsize=7)
    ax[1].grid(alpha=.3)
    fig.tight_layout()
    fig.savefig(IMG / "sponge_q_vs_u.png", dpi=110)

    # ---------------- T3: mesh
    print("\nT3: mesh (u 7, R0)")
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    rows = []
    for name, n in (("m_c1", 1), ("evap_c1", None), ("evap_c10", None), ("m_c2", 2), ("v_R0_u7_c3", 3), ("m_c3_fineout", 3), ("m_c5", 5),
                    ("m_c10", 10), ("v_R0_u7_c30", 30), ("m_mis03", None), ("m_mis026", None)):
        r = res(name)
        if not r:
            continue
        rows.append((name, n, r))
        print(f"  {name:13s} cells {r['n_zone_cells']:2d} vol x{r['zone_volume_ratio']:.3f}: Q/Qa "
              f"{r['Q_fv_W'] / r['Q_analytic_W']:.3f}, dp/dp_exp {r['dp_cfd'] / r['dp_expected']:.3f}, "
              f"u_cell/u_flux {r['u_zone'] / r['u_flux']:.3f} (min {r['u_cell_min']:.2f} max {r['u_cell_max']:.2f})")
    al = [(n, r) for name, n, r in rows if n and name != "m_c3_fineout"]
    al.sort()
    ax[0].semilogx([n for n, _ in al], [r["Q_fv_W"] / r["Q_analytic_W"] for _, r in al], "o-", label="Q / Q_1-D")
    ax[0].semilogx([n for n, _ in al], [r["dp_cfd"] / r["dp_expected"] for _, r in al], "s-", label="dp / dp_target")
    ax[0].semilogx([n for n, _ in al], [r["u_zone"] / r["u_flux"] for _, r in al], "^-",
                   label="mean cell |U| / flux velocity")
    for name, n, r in rows:
        if name.startswith("evap"):
            ax[0].plot([r["n_zone_cells"]] * 2, [r["Q_fv_W"] / r["Q_analytic_W"], r["dp_cfd"] / r["dp_expected"]],
                       "D", mfc="none", ms=7, label=f"{name}: EVAP 0.264 m, Q and dp")
        elif n is None:
            ax[0].plot([3], [r["Q_fv_W"] / r["Q_analytic_W"]], "x", ms=9,
                       label=f"{name}: zone not aligned, volume x{r['zone_volume_ratio']:.2f}")
    ax[0].axhline(1, color="k", lw=.5)
    ax[0].set_xlabel("cells along the flow in the 0.78 m zone")
    ax[0].set_title("Mesh along x, u0 7 m/s, R 0")
    ax[0].legend(fontsize=7)
    ax[0].grid(alpha=.3)
    for name, lab in (("v_R0_u7_c3", "3 cells (as SH at 0.3 m)"), ("m_c10", "10 cells"),
                      ("v_R0_u7_c30", "30 cells"), ("m_c1", "1 cell (as EVAP)")):
        if not (RUN / name / "sponge.json").exists():
            continue
        d = A.load(RUN / name)
        i = np.argsort(d["C"][:, 0])
        ax[1].plot(d["C"][i, 0], d["U"][i, 0], ".-", ms=4, label=lab)
    c = A.load(RUN / "v_R0_u7_c3")["cfg"]
    ax[1].axvspan(c["x0"], c["x1"], color="0.9")
    ax[1].set_xlim(c["x0"] - 1, c["x1"] + 1)
    ax[1].set_xlabel("x, m")
    ax[1].set_ylabel("cell-centre Ux, m/s")
    ax[1].set_title("Cell velocity through the sponge (grey), u0 7")
    ax[1].legend(fontsize=7)
    ax[1].grid(alpha=.3)
    fig.tight_layout()
    fig.savefig(IMG / "sponge_mesh.png", dpi=110)

    # ---------------- T4/T5: zone over a gap
    print("\nT4/T5: 6.7 m zone over a 2 m gap, inlet 6 m/s")
    u0, Hb, Hg = 6.0, 6.7, 2.0
    for fx in (12.73, 6.36):
        fl = fx * 0.78
        # (a) full dynamic head of the gap jet lost; (b) Borda losses vs the mean velocity downstream
        ub_a = u0 * (Hb + Hg) / (Hb + Hg * math.sqrt(fl))
        from scipy.optimize import brentq
        f = lambda ub: fl * ub ** 2 + (ub - u0) ** 2 - ((u0 * (Hb + Hg) - ub * Hb) / Hg - u0) ** 2
        ub_b = brentq(f, 0.01, u0)
        print(f"  hydraulic estimate fx {fx}: zone fraction {ub_a * Hb / (u0 * (Hb + Hg)):.2f} (jet head lost) .. "
              f"{ub_b * Hb / (u0 * (Hb + Hg)):.2f} (Borda)")
    g_rows = []
    for name in ("g_ke", "g_lam", "g_ke_grav", "g_ke_iso", "g_ke_dp1", "g_ke_R0", "g_ke_big", "g_ke_big_grav"):
        r = res(name)
        if r:
            g_rows.append((name, r))
            extra = (f" nut/nu zone {r['nut_over_nu_zone']:.0f}, gap {r['nut_over_nu_gap']:.0f}"
                     if "nut_over_nu_zone" in r else "")
            print(f"  {name:14s}: zone fraction {r['frac_zone']:.3f}, u_zone {r['u_zone_x']:.2f}, u_gap "
                  f"{r['u_gap']:.2f}, w_zone {r['w_zone_mean']:+.3f}, dp {r['dp_cfd']:.1f}, Q {r['Q_fv_W'] / 1e3:.1f} kW,"
                  f" Tout {r['Tout']:.1f}" + extra)
    names = [n for n in ("g_ke", "g_ke_grav", "g_lam", "g_ke_big_grav") if (RUN / n / "sponge.json").exists()]
    if names:
        fig, axs = plt.subplots(2, 2, figsize=(12, 6.5))
        for ax, n in zip(axs.flat, names):
            d = A.load(RUN / n)
            C, U = d["C"], d["U"]
            cs = ax.tricontourf(C[:, 0], C[:, 1], U[:, 0], levels=np.linspace(-2, 16, 19), cmap="viridis",
                                extend="both")
            m = (C[:, 0] % 0.5 < 0.11) & (C[:, 1] % 0.6 < 0.16)
            ax.quiver(C[m, 0], C[m, 1], U[m, 0], U[m, 2], scale=250, width=0.0015, color="w")
            cfg = d["cfg"]
            ax.add_patch(plt.Rectangle((cfg["x0"], cfg["zb"]), cfg["L"], cfg["H"] - cfg["zb"], fill=False,
                                       ec="r", lw=1))
            ax.set_xlim(0, 12)
            ax.set_title(n, fontsize=9)
            fig.colorbar(cs, ax=ax, label="Ux, m/s", shrink=0.8)
        fig.tight_layout()
        fig.savefig(IMG / "sponge_gap.png", dpi=110)
