"""Temperature profiles per bundle for the fouling report (English labels).

Reads a boiler-model run (summary.json, case_info.txt) and draws:
  t1_gas_path.png    gas / steam temperatures along the gas path, model vs DCS thermocouples
  t2_through_wall.png  gas -> deposit surface -> tube metal -> steam, per bundle, fouled vs clean
Usage: bundle_tprofiles.py <case_dir> [out_dir]
Gas-side alpha: EDR SH IIIb (convective 57 W/m2K at 5.3 m/s, radiation 22), scaled with the bundle
mean velocity as U^0.6. Steam film + wall: from EDR clean k 69 -> 1/69 - 1/80 m2K/W. Estimates, not CFD.
"""
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

case = Path(sys.argv[1])
out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parents[1] / "docs" / "img" / "fouling"
out.mkdir(parents=True, exist_ok=True)

S = json.loads((case / "summary.json").read_text())
info = dict(l.split(None, 1) for l in (case / "case_info.txt").read_text().splitlines() if " " in l)
MDOT, CP = float(info["MDOT"]), float(info["CP"])
R_TUBE = float(info["bundle_R"])

# gas order; key, label, probe key before bundle, DCS thermocouple before bundle
BUNDLES = [("EVAP", "EVAP", None, None), ("SH1", "SH IIIb", "before_SH1", 702),
           ("SH2", "SH IIIa", "before_SH2", 681), ("SH3", "SH II", "before_SH3", 655),
           ("SH4", "SH I", "before_SH4", 621)]
UX = {"EVAP": 6.87, "SH1": 5.76, "SH2": 3.38, "SH3": 2.51, "SH4": 3.66}   # summary.txt, bundle mean Ux
T_EVAP_IN = 711.0          # summary.txt: whole section before the evaporator
T_SAT = 250.4              # 40 bar
DCS_STEAM = {"SH4": (251, 291), "SH3": (290, 343), "SH2": (341, 395), "SH1": (394, 441)}
INK, MUTED, RED, BLUE = "#222222", "#777777", "#b3261e", "#1f5fa8"
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})


def alpha_gas(key):
    return 57.0 * (UX[key] / 5.3) ** 0.6 + 22.0


R_STEAM_WALL = 1 / 69.0 - 1 / 80.0   # steam film + wall, from EDR clean k
R_EVAP_WALL = 0.0005                  # boiling water + wall (estimate)

rows = []
for key, lab, probe, dcs in BUNDLES:
    t_in = T_EVAP_IN if probe is None else S["bulk"][probe]["above"][0]
    m = MDOT * S["through_pct"][key] / 100
    t_out = t_in - S["Q_MW"][key] * 1e6 / (m * CP)
    tg = 0.5 * (t_in + t_out)
    ts = T_SAT if key == "EVAP" else float(np.mean(S["steam"][key]))
    ag = alpha_gas(key)
    rsw = R_EVAP_WALL if key == "EVAP" else R_STEAM_WALL
    q = (tg - ts) / (1 / ag + R_TUBE + rsw)
    qc = (tg - ts) / (1 / ag + rsw)
    rows.append(dict(key=key, lab=lab, t_in=t_in, t_out=t_out, tg=tg, ts=ts, ag=ag, q=q, qc=qc,
                     t_dep=tg - q / ag, t_met=ts + q * rsw, t_met_c=ts + qc * rsw, dcs=dcs, m=m))

# ---- t1: gas path -------------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(10, 5))
xb = np.arange(len(rows)) * 2.0
for x, r in zip(xb, rows):
    ax.axvspan(x, x + 1, color="#eeeeee", zorder=0)
    ax.text(x + 0.5, 735, r["lab"], ha="center", color=INK)
    ax.text(x + 0.5, 722, f"{S['through_pct'][r['key']]:.0f}% of gas", ha="center", color=MUTED, fontsize=9)
    ax.plot([x, x + 1], [r["t_in"], r["t_out"]], color=RED, lw=2.2)
    if r["key"] != "EVAP":
        s_in, s_out = S["steam"][r["key"]]
        ax.plot([x + 1, x], [s_in, s_out], color=BLUE, lw=2.2)        # counter-flow drawing
        d_in, d_out = DCS_STEAM[r["key"]]
        ax.plot([x + 1, x], [d_in, d_out], "o", color=BLUE, mfc="white", ms=6)
    else:
        ax.plot([x, x + 1], [T_SAT, T_SAT], color=BLUE, lw=2.2)
    if r["dcs"]:
        ax.plot([x - 0.5], [r["dcs"]], "s", color=RED, mfc="white", ms=7)
    if x > 0:
        prev = rows[int(x / 2) - 1]
        ax.plot([x - 1, x], [prev["t_out"], r["t_in"]], color=RED, lw=1, ls=":")
        bel = S["bulk"][BUNDLES[int(x / 2)][2]]["below"][0]
        if bel:
            ax.plot([x - 0.5], [bel], "v", color=MUTED, ms=6)
out_T = S["bulk"]["outlet"]["all"][0]
ax.plot([xb[-1] + 1.6], [out_T], "D", color=RED, ms=6)
ax.plot([xb[-1] + 1.6], [618], "s", color=RED, mfc="white", ms=7)
ax.text(xb[-1] + 1.6, out_T + 10, "outlet", ha="center", color=MUTED, fontsize=9)
ax.plot([], [], color=RED, lw=2.2, label="gas through bundle (model, bulk above bundle bottom)")
ax.plot([], [], "v", color=MUTED, label="gas bypassing under the bundle (model)")
ax.plot([], [], "s", color=RED, mfc="white", label="gas, DCS thermocouple")
ax.plot([], [], color=BLUE, lw=2.2, label="steam / water (model)")
ax.plot([], [], "o", color=BLUE, mfc="white", label="steam, DCS")
ax.set_xticks([])
ax.set_xlabel("gas path  →")
ax.set_ylabel("T, °C")
ax.set_ylim(230, 750)
ax.set_xlim(-1, xb[-1] + 2.2)
ax.legend(frameon=False, fontsize=9, loc="center right", bbox_to_anchor=(1.0, 0.42))
ax.set_title(f"Gas and steam temperatures by bundle (model, tube deposit R {R_TUBE} m²K/W, regime A)", loc="left")
fig.tight_layout()
fig.savefig(out / "t1_gas_path.png", dpi=150)
plt.close(fig)

# ---- t2: through-wall, clean / intermediate (contract psi 0.4) / actual ------------------------------
CASES = [(0.0, "clean, R 0", "#2a7f3e"), (0.022, "contract ψ 0.4, R 0.022", "#c98a00"),
         (R_TUBE, f"actual (model), R {R_TUBE}", RED)]


def wall_profile(r, R):
    rsw = R_EVAP_WALL if r["key"] == "EVAP" else R_STEAM_WALL
    q = (r["tg"] - r["ts"]) / (1 / r["ag"] + R + rsw)
    return q, r["tg"] - q / r["ag"], r["ts"] + q * rsw


fig, axs = plt.subplots(1, len(rows), figsize=(15, 5.2), sharey=True)
for a, r in zip(axs, rows):
    x_dep = 2 - R_TUBE / R_TUBE          # deposit thickness drawn proportional to R
    a.axvspan(x_dep, 2, color="#c8b38a", alpha=0.45, lw=0)
    a.axvspan(2, 2.3, color="#9aa3ad", lw=0)
    qs = []
    for i, (R, lab, col) in enumerate(CASES):
        q, t_dep, t_met = wall_profile(r, R)
        xd = 2 - R / R_TUBE
        a.plot([0, xd, 2, 3], [r["tg"], t_dep, t_met, r["ts"]], color=col, lw=2, marker="o", ms=3.5)
        if R > 0:
            a.text(xd - 0.05, t_dep + 10, f"{t_dep:.0f}", fontsize=9, color=col, ha="right")
        a.text(2.35, r["ts"] + 95 - 28 * i, f"{t_met:.0f}", fontsize=9, color=col, va="center")
        qs.append(q / 1e3)
    a.set_xticks([0, 1.5, 2.15, 3])
    a.set_xticklabels(["gas", "deposit", "metal", "steam" if r["key"] != "EVAP" else "water"], fontsize=9)
    a.set_title(f"{r['lab']}\nq {qs[0]:.1f} / {qs[1]:.1f} / {qs[2]:.1f} kW/m²", fontsize=10)
    a.set_xlim(-0.2, 3.3)
    for R, lab, col in CASES:
        a.plot([], [], color=col, lw=2, label=lab)
axs[0].set_ylabel("T, °C")
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, frameon=False, fontsize=10, loc="upper right", ncol=3)
fig.suptitle("Through-wall temperature profile, bundle mean: clean / intermediate / actual fouling", x=0.01, ha="left")
fig.text(0.01, 0.01, "Estimate: gas and steam T from the model run (held fixed), gas α from EDR scaled with bundle velocity; "
         "deposit layer drawn proportional to R. q in titles: clean / contract / actual.", fontsize=9, color=MUTED)
fig.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig(out / "t2_through_wall.png", dpi=150)
plt.close(fig)

for r in rows:
    print(f"{r['lab']:8s} gas {r['t_in']:.0f}->{r['t_out']:.0f} ({r['m']:.0f} kg/s) steam {r['ts']:.0f} "
          f"ag {r['ag']:.0f} q {r['q']/1e3:.1f} (clean {r['qc']/1e3:.1f}) deposit surf {r['t_dep']:.0f} "
          f"metal {r['t_met']:.0f} (clean {r['t_met_c']:.0f})")
