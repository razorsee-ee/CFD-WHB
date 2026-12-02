"""Schematic figures on gas-side fouling theory for the WHB report.

Writes docs/img/fouling/*.png. Numbers: clean k of SH IIIb from EDR (~69 W/m2K),
design psi 0.7, contract psi 0.4, actual k ~14.6 W/m2K (model/EDR calibration).
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Wedge, Polygon, FancyArrowPatch

OUT = Path(__file__).resolve().parents[1] / "docs" / "img" / "fouling"
OUT.mkdir(parents=True, exist_ok=True)

K_CLEAN = 69.0
POINTS = [("design ψ 0.7", 0.7, "#2a7f3e"), ("contract ψ 0.4", 0.4, "#c98a00"),
          ("actual ψ ≈ 0.21", 14.6 / K_CLEAN, "#b3261e")]
INK, MUTED = "#222222", "#777777"
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})


def r_of_psi(psi, k=K_CLEAN):
    return (1.0 / psi - 1.0) / k


def fig_layers():
    """Tube wall with deposit: layers and temperature profile, series resistances."""
    fig, ax = plt.subplots(figsize=(9, 4.6))
    # layer x-coordinates (schematic, not to scale)
    x = dict(gas=0.0, film=1.6, dep=2.4, wall=4.4, steam_film=5.2, steam=5.8, end=7.4)
    ax.axvspan(x["gas"], x["dep"], color="#fde9d9")
    ax.axvspan(x["dep"], x["wall"], color="#c8b38a")
    ax.axvspan(x["wall"], x["steam_film"], color="#9aa3ad")
    ax.axvspan(x["steam_film"], x["end"], color="#dbe8f5")
    for name, xc, y in [("gas\n~650 °C", 0.7, 0.93), ("deposit\n(ash, CaSO₄)", 3.4, 0.93),
                        ("wall\nsteel", 4.8, 0.93), ("steam\n~400 °C", 6.5, 0.93)]:
        ax.text(xc, y, name, ha="center", va="top", transform=ax.get_xaxis_transform(), color=INK)
    # temperature profile (relative): gas film drop, big drop in deposit, small in wall/steam film
    xs = [0, x["film"], x["dep"], x["wall"], x["steam_film"], x["steam"], x["end"]]
    ts = [650, 650, 610, 455, 450, 405, 400]
    ax.plot(xs, ts, color=INK, lw=2.2)
    ax.set_ylabel("T, °C")
    ax.set_ylim(370, 700)
    ax.set_xticks([])
    ax.set_xlim(0, x["end"])
    ax.text(1.9, 560, "1/α_g\ngas\nboundary layer", ha="center", color=MUTED, fontsize=10)
    ax.text(3.0, 470, "R = δ/λ\nlargest\ndrop", ha="center", color=INK, fontsize=10)
    ax.text(5.5, 470, "1/α_s", ha="center", color=MUTED, fontsize=10)
    ax.text(0.15, 385, "1/k = 1/α_g + R + δ_w/λ_w + 1/α_s",
            fontsize=12, color=INK, family="DejaVu Sans")
    ax.set_title("Thermal resistances in series: the deposit is the largest", loc="left")
    fig.tight_layout()
    fig.savefig(OUT / "f1_layers.png", dpi=150)
    plt.close(fig)


def fig_psi():
    """psi = k_dirty/k_clean versus R for several clean k."""
    R = np.linspace(0, 0.07, 300)
    fig, ax = plt.subplots(figsize=(8, 4.8))
    for k, ls, lab in [(40, "--", "k_clean 40"), (K_CLEAN, "-", "k_clean 69 (SH IIIb, EDR)"),
                       (100, ":", "k_clean 100")]:
        ax.plot(R, 1 / (1 + R * k), ls=ls, color=INK if k == K_CLEAN else MUTED, lw=2 if k == K_CLEAN else 1.4,
                label=lab)
    for lab, psi, col in POINTS:
        r = r_of_psi(psi)
        ax.plot([r], [psi], "o", ms=9, color=col, mec="white", mew=2, zorder=5)
        ax.annotate(f"{lab}\nR ≈ {r:.3f}", (r, psi), xytext=(10, 8), textcoords="offset points", color=INK)
    ax.set_xlabel("R, m²·K/W")
    ax.set_ylabel("ψ = k_fouled / k_clean")
    ax.set_ylim(0, 1.05)
    ax.set_xlim(0, 0.07)
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, loc="upper right")
    ax.set_title("ψ = k_fouled/k_clean versus deposit R", loc="left")
    fig.tight_layout()
    fig.savefig(OUT / "f2_psi_R.png", dpi=150)
    plt.close(fig)


def fig_thickness():
    """Deposit thickness delta = R*lambda needed for a given R."""
    lam = np.linspace(0.05, 1.0, 200)
    fig, ax = plt.subplots(figsize=(8, 4.6))
    for lab, psi, col in POINTS:
        r = r_of_psi(psi)
        ax.plot(lam, r * lam * 1000, color=col, lw=2)
        ax.text(1.0, r * 1.0 * 1000, f"  {lab} (R {r:.3f})", va="center", color=INK, fontsize=10)
    ax.axvspan(0.1, 0.3, color="#eeeeee", zorder=0)
    ax.text(0.2, 52, "loose\nash", ha="center", color=MUTED, fontsize=10)
    ax.axvspan(0.5, 1.0, color="#f6f6f6", zorder=0)
    ax.text(0.75, 52, "sintered /\nsulphated", ha="center", color=MUTED, fontsize=10)
    ax.set_xlabel("deposit λ, W/(m·K)")
    ax.set_ylabel("thickness δ = R·λ, mm")
    ax.set_xlim(0.05, 1.0)
    ax.set_ylim(0, 60)
    ax.grid(alpha=0.25)
    ax.set_title("Deposit thickness giving a given R (λ approximate)", loc="left")
    fig.subplots_adjust(right=0.72)
    fig.savefig(OUT / "f3_thickness.png", dpi=150)
    plt.close(fig)


def fig_growth():
    """Fouling growth laws and the soot-blowing saw-tooth."""
    t = np.linspace(0, 10, 1000)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    Rinf, tau = 0.05, 2.0
    ax[0].plot(t, 0.008 * t, color=MUTED, ls="--", label="linear (sticks, no removal)")
    ax[0].plot(t, Rinf * np.sqrt(t / 10), color=MUTED, ls=":", label="falling rate")
    ax[0].plot(t, Rinf * (1 - np.exp(-t / tau)), color=INK, lw=2, label="asymptotic (Kern–Seaton)")
    ax[0].axhline(Rinf, color=MUTED, lw=0.8)
    ax[0].text(0.1, Rinf + 0.002, "R∞: deposition = removal by flow", color=MUTED, fontsize=10)
    ax[0].set_xlabel("time, relative")
    ax[0].set_ylabel("R, m²·K/W")
    ax[0].set_ylim(0, 0.075)
    ax[0].legend(frameon=False, fontsize=9, loc="lower right")
    ax[0].set_title("Growth laws R(t)", loc="left")
    # saw-tooth: soot blowing removes part of the deposit, a hard base layer remains
    period, base = 2.5, 0.025
    r = np.empty_like(t)
    r0 = 0.0
    for i, ti in enumerate(t):
        n = int(ti // period)
        tl = ti - n * period
        start = 0.0 if n == 0 else base
        r[i] = start + (Rinf - start) * (1 - np.exp(-tl / 1.2))
    ax[1].plot(t, r, color=INK, lw=2)
    ax[1].axhline(base, color="#b3261e", ls="--", lw=1)
    ax[1].text(0.1, base - 0.006, "hard layer: not removed by soot blowing", color="#b3261e", fontsize=10)
    ax[1].text(8.0, 0.051, "before blowing", color=MUTED, fontsize=9)
    ax[1].text(7.6, 0.03, "after", color=MUTED, fontsize=9)
    ax[1].set_xlabel("time, relative (soot blowing every 2.5)")
    ax[1].set_title("With soot blowing: saw-tooth above a hard layer", loc="left")
    fig.tight_layout()
    fig.savefig(OUT / "f4_growth.png", dpi=150)
    plt.close(fig)


def fig_shapes():
    """Deposit shapes on an in-line tube and their effect on heat transfer and dp."""
    fig, axs = plt.subplots(1, 4, figsize=(12, 3.8))
    d, S1 = 38.0, 100.0
    titles = ["clean", "windward ridge\n(typical)", "all around", "on sides / bridging"]
    notes = ["", "k ↓, Δp ↓ or =\n(CFD: ×0.44)", "k ↓↓, narrower lane →\nΔp ↑", "narrower lane →\nΔp ↑↑ (×1.8 at 8 mm)"]
    for a, title, note, kind in zip(axs, titles, notes, range(4)):
        a.set_aspect("equal")
        a.axis("off")
        a.set_xlim(-60, 60)
        a.set_ylim(-S1 / 2 - 5, S1 + S1 / 2 + 5)
        for yc in (0, S1 / 2 + S1 / 2):
            yc = yc if yc == 0 else S1
            if kind == 1:
                a.add_patch(Polygon([[-d / 2 - 14, yc], [-6, yc + d / 2 - 2], [-6, yc - d / 2 + 2]],
                                    color="#c8b38a"))
                a.add_patch(Wedge((0, yc), d / 2 + 2.4, 120, 240, width=2.4, color="#c8b38a"))
                a.add_patch(Wedge((0, yc), d / 2 + 2.4, -60, 60, width=2.4, color="#c8b38a"))
            elif kind == 2:
                a.add_patch(Circle((0, yc), d / 2 + 6, color="#c8b38a"))
            elif kind == 3:
                a.add_patch(Wedge((0, yc), d / 2 + 8, 50, 130, width=8, color="#c8b38a"))
                a.add_patch(Wedge((0, yc), d / 2 + 8, 230, 310, width=8, color="#c8b38a"))
            a.add_patch(Circle((0, yc), d / 2, color="#9aa3ad"))
        a.add_patch(FancyArrowPatch((-58, S1 / 2), (-30, S1 / 2), arrowstyle="-|>", mutation_scale=14, color=MUTED))
        a.text(-58, S1 / 2 + 6, "gas", color=MUTED, fontsize=9)
        a.set_title(title, fontsize=11)
        a.text(0, -S1 / 2 + 2, note, ha="center", va="bottom", fontsize=10, color=INK)
    fig.suptitle("Deposit shape on an in-line bank: heat transfer and pressure drop", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(OUT / "f5_shapes.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    fig_layers()
    fig_psi()
    fig_thickness()
    fig_growth()
    fig_shapes()
    print("written to", OUT)
