"""Compare boiler states (summary.json of each run) against DCS on one sheet.

python model/compare_states.py <out.png> "<summary.json>|<label>" ...
"""
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

out = sys.argv[1]
runs = [(json.load(open(s.split("|")[0])), s.split("|")[1]) for s in sys.argv[2:]]
DCS = {"T_out": 622, "Q_sh": 7.53, "steam_kg": 14.74, "steam_T": 407, "tc": [711.6, 684.5, 661.4, 634.1]}
labels = ["DCS 09.12"] + [l for _, l in runs]
cols = ["k"] + list(plt.cm.tab10.colors[:len(runs)])


def evap(d):
    return d["Q_gas_MW"] - d["Q_sh_MW"]


rows = [
    ("Gas at outlet, °C", [DCS["T_out"]] + [d["T_out_patch"] for d, _ in runs], "%.0f"),
    ("Heat from gas, MW", [np.nan] + [d["Q_gas_MW"] for d, _ in runs], "%.1f"),
    ("  of it superheaters, MW", [DCS["Q_sh"]] + [d["Q_sh_MW"] for d, _ in runs], "%.2f"),
    ("  of it evaporation (walls + evaporator), MW", [np.nan] + [evap(d) for d, _ in runs], "%.1f"),
    ("Steam out, kg/s", [DCS["steam_kg"]] + [d.get("steam_out_kg_s", np.nan) for d, _ in runs], "%.1f"),
    ("Steam out, °C", [DCS["steam_T"]] + [d["steam_out"] for d, _ in runs], "%.0f"),
    ("Sprays total, kg/s", [0.78] + [sum(d.get("sprays_kg_s", {}).values()) for d, _ in runs], "%.2f"),
    ("Δp static inlet–outlet, Pa", [np.nan] + [d["dp_Pa"] for d, _ in runs], "%.0f"),
    ("Δp as top transmitter (+308 Pa), mbar", [5.5] + [(d["dp_Pa"] + 308) / 100 for d, _ in runs], "%.2f"),
]
fig = plt.figure(figsize=(16, 11))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.1])
for i, (key, title, fmt) in enumerate((("T_out", "Gas at outlet, °C", "%.0f"), ("Q_sh", "Superheaters, MW", "%.2f"),
                                        ("steam_T", "Steam out, °C (sprays to 450 °C)", "%.0f"))):
    ax = fig.add_subplot(gs[0, i])
    v = [rows[{"T_out": 0, "Q_sh": 2, "steam_T": 5}[key]][1][j] for j in range(len(labels))]
    b = ax.bar(range(len(labels)), v, color=cols)
    ax.bar_label(b, fmt=fmt, fontsize=8)
    ax.set_xticks(range(len(labels)), labels, rotation=20, ha="right", fontsize=8)
    ax.set_title(title, fontsize=10); ax.grid(alpha=0.3, axis="y")
ax = fig.add_subplot(gs[1, 0:2])
ax.axis("off")
cell = [[(f % v) if not (isinstance(v, float) and np.isnan(v)) else "—" for v in vals] for _, vals, f in rows]
tb = ax.table(cellText=cell, rowLabels=[r[0] for r in rows], colLabels=labels, loc="center", cellLoc="center")
tb.auto_set_font_size(False); tb.set_fontsize(9); tb.scale(1, 1.6)
ax = fig.add_subplot(gs[1, 2])
names = ["before\nSH IIIb", "before\nSH IIIa", "before\nSH II", "before\nSH I"]
ax.plot(range(4), DCS["tc"], "ks-", lw=2, label="DCS 09.12")
for (d, l), c in zip(runs, cols[1:]):
    ax.plot(range(4), [d["probes"][f"tc_SH{k}"] for k in (1, 2, 3, 4)], "o-", color=c, label=l)
ax.set_xticks(range(4), names, fontsize=8); ax.set_ylabel("°C"); ax.grid(alpha=0.3); ax.legend(fontsize=7)
ax.set_title("Thermocouples 1.6 m below the ceiling", fontsize=10)
fig.suptitle("Boiler states vs DCS 09.12 (same gas: 753 °C, 86.4 kg/s; cyclone inlet profile; 0.15 m unless noted)",
             fontsize=12)
fig.tight_layout()
fig.savefig(out, dpi=110)
print("done", out)
