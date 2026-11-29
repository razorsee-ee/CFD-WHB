"""Pictures for the resolved tube-bank matrix: dp(t) of transient cases and Eu (CFD / Gaddis / model) per case.

    python model/bank_plots.py [bank_dir] [out_dir]
    defaults: $FOAM_RUN/bank  docs/img/bank      (needs bank_dir/summary.txt from model/bank_result.py)
"""
import os
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BANK = Path(sys.argv[1] if len(sys.argv) > 1 else Path(os.environ.get("FOAM_RUN", "~/OpenFOAM/ed-14/run")).expanduser() / "bank")
OUT = Path(sys.argv[2] if len(sys.argv) > 2 else Path(__file__).resolve().parents[1] / "docs" / "img" / "bank")
OUT.mkdir(parents=True, exist_ok=True)
NUM = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")


def forces_dp(case):
    info = dict(l.split(None, 1) for l in (case / "case_info.txt").read_text().splitlines())
    A = float(info["A_channel"])
    t, dp = [], []
    for f in sorted((case / "postProcessing" / "forces").glob("*/forces.dat"), key=lambda p: float(p.parent.name)):
        for line in f.read_text().splitlines():
            if line.startswith("#"):
                continue
            n = [float(x) for x in NUM.findall(line)]
            if len(n) >= 5:
                t.append(n[0])
                dp.append((n[1] + n[4]) / A)
    return t, dp


def smooth(t, v, width=0.05):
    """Running mean over a time window (s), on a thinned grid."""
    out_t, out_v, j, s = [], [], 0, 0.0
    for i in range(len(t)):
        s += v[i]
        while t[i] - t[j] > width:
            s -= v[j]
            j += 1
        if i % 50 == 0:
            out_t.append(t[i])
            out_v.append(s / (i - j + 1))
    return out_t, out_v


# --- dp(t) of transient cases
cases = sorted(c for c in BANK.iterdir() if (c / "case_info.txt").is_file() and "transient 0" not in (c / "case_info.txt").read_text()
               and (c / "postProcessing" / "forces").is_dir())
cases = [c for c in cases if float(dict(l.split(None, 1) for l in (c / "case_info.txt").read_text().splitlines()).get("transient", 0)) > 0]
fig, ax = plt.subplots(figsize=(9, 5))
for c in cases:
    t, dp = forces_dp(c)
    if t:
        ts, ds = smooth(t, dp)
        ax.plot(ts, ds, lw=1.5, label=c.name)
ax.set_xlabel("t, s")
ax.set_ylabel("dp of bundle (tube force / area), Pa  [0.05 s running mean]")
ax.set_title("Transient bank cases: pressure drop vs time")
ax.grid(alpha=0.3)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(OUT / "bank_dp_t.png", dpi=110)

# --- Eu per case from summary.txt
rows = []
for line in (BANK / "summary.txt").read_text().splitlines()[1:]:
    p = line.split()
    if len(p) == 11:
        rows.append((p[0], float(p[1]), float(p[7]), float(p[8]), float(p[9])))
rows.sort(key=lambda r: ("_tr" not in r[0] and "_lm" not in r[0] and "_lam" not in r[0], r[0]))
fig, ax = plt.subplots(figsize=(max(8, 0.55 * len(rows)), 5))
x = range(len(rows))
ax.bar([i - 0.27 for i in x], [r[2] for r in rows], 0.27, label="CFD")
ax.bar(list(x), [r[3] for r in rows], 0.27, label="Gaddis (VDI)")
ax.bar([i + 0.27 for i in x], [r[4] for r in rows], 0.27, label="model now")
for i, r in enumerate(rows):
    ax.text(i - 0.27, r[2], f"{r[2] / r[3]:.2f}", ha="center", va="bottom", fontsize=7)
ax.set_xticks(list(x))
ax.set_xticklabels([r[0] for r in rows], rotation=60, ha="right", fontsize=8)
ax.set_ylabel("Eu per row (u_max)")
ax.set_title("Bank Euler number (label = CFD / Gaddis; steady SST cases not converged)", fontsize=10)
ax.grid(axis="y", alpha=0.3)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=3)
fig.tight_layout()
fig.savefig(OUT / "bank_eu.png", dpi=110)
print("written:", OUT / "bank_dp_t.png", OUT / "bank_eu.png")
