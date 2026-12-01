"""Instantaneous |U| and static pressure (field + section mean along x) of each transient bank case at its last written time (whole domain around the bundle).

    python model/bank_fields.py [bank_dir] [out_dir]      defaults: $FOAM_RUN/bank  docs/img/bank/fields
Needs cell centres: foamPostProcess -case <case> -func writeCellCentres -time <last>.
"""
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.tri as mtri  # noqa: E402
import numpy as np  # noqa: E402
from fluidfoam import readscalar, readvector  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

BANK = Path(sys.argv[1] if len(sys.argv) > 1 else Path(os.environ.get("FOAM_RUN", "~/OpenFOAM/ed-14/run")).expanduser() / "bank")
OUT = Path(sys.argv[2] if len(sys.argv) > 2 else Path(__file__).resolve().parents[1] / "docs" / "img" / "bank" / "fields")
OUT.mkdir(parents=True, exist_ok=True)
dp = {}
for line in (BANK / "summary.txt").read_text().splitlines()[1:]:
    p = line.split()
    if len(p) == 11:
        dp[p[0]] = (float(p[4]), float(p[7]), float(p[10]))

for c in sorted(BANK.iterdir()):
    ci = c / "case_info.txt"
    if not ci.is_file():
        continue
    info = dict(l.split(None, 1) for l in ci.read_text().splitlines())
    if float(info.get("transient", 0)) <= 0:
        continue
    t = sorted((d.name for d in c.iterdir() if d.name.replace(".", "").isdigit() and d.name != "0"), key=float)[-1]
    if not (c / t / "C").exists():
        print("skip (no cell centres):", c.name)
        continue
    X, Y, _ = readvector(str(c), t, "C", verbose=False)
    U = readvector(str(c), t, "U", verbose=False)
    s = np.hypot(U[0], U[1])
    h = cKDTree(np.c_[X, Y]).query(np.c_[X, Y], k=7)[0][:, -1]         # local cell size (largest of 6 neighbours: stretched cells)
    tri = mtri.Triangulation(X, Y)
    xt, yt = X[tri.triangles], Y[tri.triangles]
    edge = np.max(np.hypot(xt - np.roll(xt, 1, 1), yt - np.roll(yt, 1, 1)), axis=1)
    tri.set_mask(edge > 3 * np.max(h[tri.triangles], axis=1))           # drop triangles spanning the tubes
    U0 = float(info["U0"])
    rho = float(info["rho"])
    p = readscalar(str(c), t, "p", verbose=False) * rho                # incompressibleFluid: kinematic p -> Pa
    p -= np.median(p[X > X.max() - 0.05])                               # relative to the outlet
    vmax = 3.2 * U0
    fig, axs = plt.subplots(3, 1, figsize=(13, 10), constrained_layout=True,
                            gridspec_kw={"height_ratios": [1, 1, 0.9]})
    cs = axs[0].tricontourf(tri, np.clip(s, 0, vmax), np.linspace(0, vmax, 33), cmap="viridis")
    fig.colorbar(cs, ax=axs[0], label="|U|, m/s", shrink=0.9)
    plo, phi = np.percentile(p, 1), np.percentile(p, 99.5)
    cp = axs[1].tricontourf(tri, np.clip(p, plo, phi), np.linspace(plo, phi, 33), cmap="coolwarm")
    fig.colorbar(cp, ax=axs[1], label="p - p_outlet, Pa", shrink=0.9)
    for ax in axs[:2]:
        ax.set_aspect("equal")
        ax.set_ylabel("y, m")
    # section mean of p along x (plain mean of cell values in 5 mm bins; tubes excluded by construction)
    bins = np.arange(X.min(), X.max() + 0.005, 0.005)
    k = np.digitize(X, bins)
    xm = np.array([X[k == i].mean() for i in np.unique(k)])
    pm = np.array([p[k == i].mean() for i in np.unique(k)])
    axs[2].plot(xm, pm, lw=1.3)
    axs[2].set_xlim(axs[0].get_xlim())
    axs[2].set_ylabel("section-mean p, Pa")
    axs[2].set_xlabel("x, m (flow ->)")
    axs[2].grid(alpha=0.3)
    d, eu, r = dp.get(c.name, (float("nan"),) * 3)
    dep = info.get("deposit_mm", "0").strip()
    shape = info.get("dep_shape", "uniform").strip()
    fig.suptitle(f"{c.name}: {info['bundle'].strip()}, U0 {U0:g} m/s, {info.get('model', 'SST').strip()}, deposit {dep} mm"
                 f"{' ' + shape if dep not in ('0', '0.0') else ''}; t = {t} s (instantaneous); "
                 f"time-mean dp {d:.1f} Pa, Eu {eu:.3f} = {r:.2f}x Gaddis", fontsize=11)
    fig.savefig(OUT / f"{c.name}.png", dpi=100)
    plt.close(fig)
    print("written:", OUT / f"{c.name}.png")
