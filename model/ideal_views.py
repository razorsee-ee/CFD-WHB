"""Clean views of a boiler run with thermocouples and a DCS vs SIM comparison.

python model/ideal_views.py <case_dir> [<reference_summary.json>|<label>] [--time <dir>] [--tag <name>]

Images (written into the case dir):
  iv_long.png  - longitudinal section at mid-width: T with thermocouples (SIM / DCS / difference), |U| with
                 streamlines, p_rgh. Fields are interpolated onto a fine grid and clipped by the exact side
                 contour of the boiler (no "bridge" over the ridge between the hoppers, no stair-step walls).
  iv_dcs.png   - DCS vs SIM: gas at the thermocouples and the outlet, steam after each stage, stage heat,
                 boiler pressure drop (as absolute, gauge and impulse-line readings), optionally a reference
                 run (e.g. the calibrated fouled k1d) as a third series.
Field names: T, U, p_rgh by default; with --mean the time-averaged TMean, UMean, p_rghMean are used.
"""
import argparse
import json
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch
from scipy.interpolate import griddata

sys.path.insert(0, str(Path(__file__).resolve().parent))
import geometry as g

ap = argparse.ArgumentParser()
ap.add_argument("case")
ap.add_argument("ref", nargs="?", default="", help="reference summary.json|label")
ap.add_argument("--time", default="")
ap.add_argument("--mean", action="store_true")
ap.add_argument("--tag", default="")
ap.add_argument("--title", default="")
ap.add_argument("--dcs_steam", default="252.5,297.2,354.0,403.3,429.0",
                help="steam T: drum, after SH I, II, IIIa, IIIb (DCS 09.12 stable period: 251.6,298.1,359.1,404.4,434)")
a = ap.parse_args()
case = Path(a.case)
info = dict(l.split(" ", 1) for l in (case / "case_info.txt").read_text().splitlines() if " " in l)
S = json.loads((case / "summary.json").read_text())
R = json.loads(Path(a.ref.split("|")[0]).read_text()) if a.ref else None
RLAB = a.ref.split("|")[1] if "|" in a.ref else "reference"
RES, NY = float(info["RES"]), int(float(info["NY"]))
Zh, Zc = g.Z_HOP, g.Z_CEIL
TITLE = a.title or case.name
sfx = f"_{a.tag}" if a.tag else ""

# DCS 09.12 (docs/runs/recal_dcs3)
DCS_TC = dict(zip(("SH1", "SH2", "SH3", "SH4"), (float(v) for v in info.get("dcs_gas", "711.6,684.5,661.4,634.1,622").split(",")[:4])))
DCS_OUT = float(info.get("dcs_gas", "0,0,0,0,622").split(",")[4])
DCS_Q = dict(zip(("SH4", "SH3", "SH2", "SH1"), (float(v) for v in info.get("dcs_q", "2.03,2.12,2.11,1.27").split(","))))
DCS_STEAM = dict(zip(("in", "SH4", "SH3", "SH2", "SH1"), map(float, a.dcs_steam.split(","))))   # after each stage (II, IIIb by balance)
DCS_DP = {"line": 550.0, "two sensors": 275.0}                                     # Pa, Ed 11.12
STAGE = {"EVAP": "Evaporator", "SH1": "SH IIIb", "SH2": "SH IIIa", "SH3": "SH II", "SH4": "SH I"}
TC_X = [float(v) for v in info.get("tc_x", "10.66,12.97,16.08,17.65").split(",")]
TC_Z = Zc - float(info.get("tc_depth", 1.6))


def fluid_polygon():
    """Side contour (x, z) of the gas space at mid-width, hoppers cut at the ash level."""
    za1 = float(info.get("Z_ASH", 0.0))
    za2 = za1   # hoppers nearly identical (case_info has only Z_ASH)

    def on(p0, p1, z):
        t = (z - p0[1]) / (p1[1] - p0[1])
        return (p0[0] + t * (p1[0] - p0[0]), z)
    h1l, h1r = ((g.HOP1_BOT[0], 0.0), (0.0, Zh)), ((g.HOP1_BOT[1], 0.0), (g.X_APEX, Zh))
    h2l, h2r = ((g.HOP2_BOT[0], 0.0), (g.X_APEX, Zh)), ((g.HOP2_BOT[1], 0.0), (g.X_RIGHT, Zh))
    C = 0.0 if info.get("corner", "0.95") in ("0", "0.0") else g.CORNER
    xo_end = g.X_OUT + g.OUTLET_EXT
    pts = [g.INLET_INNER, g.BEND_INNER, (0.0, Zh), on(*h1l, za1), on(*h1r, za1), (g.X_APEX, Zh),
           on(*h2l, za2), on(*h2r, za2), (g.X_RIGHT, Zh), (g.X_OUT, g.Z_OUT_BOT), (xo_end, g.Z_OUT_BOT),
           (xo_end, g.Z_OUT_TOP), (g.X_OUT, g.Z_OUT_TOP), (g.X_RIGHT, Zc), (g.SHAFT + C, Zc), (g.SHAFT, Zc + C),
           g.BEND_OUTER, g.INLET_OUTER, g.INLET_INNER]
    return np.array(pts)


def latest():
    if a.time:
        return case / a.time
    ts = [p for p in case.iterdir() if p.is_dir() and re.fullmatch(r"[0-9.e+-]+", p.name) and float(p.name) > 0]
    return max(ts, key=lambda p: float(p.name))


def read(path):
    txt = path.read_text(errors="replace")
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", txt)
    n, body = int(m.group(2)), txt[m.end():]
    if m.group(1) == "vector":
        return np.array([[float(v) for v in s.split()] for s in re.findall(r"\(([^()]+)\)", body)[:n]])
    return np.array([float(v) for v in body.split(")")[0].split()[:n]])


t = latest()
sufx = "Mean" if a.mean else ""
C = read(t / "C")
U = read(t / f"U{sufx}")
T = read(t / f"T{sufx}") - 273.15
P = read(t / f"p_rgh{sufx}") if (t / f"p_rgh{sufx}").exists() else None
x, y, z = C.T
half = np.where(z >= Zh, g.W, g.W_HOP_BOT + (g.W - g.W_HOP_BOT) * z / Zh) / 2
sel = np.abs(y) < 1.6 * half / NY + 1e-9               # two middle cell layers, averaged by griddata
poly = fluid_polygon()
path = MPath(poly)
dx = min(0.05, RES / 3)
gx = np.arange(poly[:, 0].min() - 0.2, poly[:, 0].max() + 0.2, dx)
gz = np.arange(poly[:, 1].min() - 0.2, poly[:, 1].max() + 0.2, dx)
GX, GZ = np.meshgrid(gx, gz)
inside = path.contains_points(np.c_[GX.ravel(), GZ.ravel()], radius=dx).reshape(GX.shape)
pts = np.c_[x[sel], z[sel]]


def grid(f):
    lin = griddata(pts, f, (GX, GZ), method="linear")
    near = griddata(pts, f, (GX, GZ), method="nearest")
    out = np.where(np.isnan(lin), near, lin)
    return np.ma.masked_where(~inside, out)


def frame(ax):
    ax.add_patch(PathPatch(path, fill=False, ec="k", lw=1.0, zorder=5))
    for n, x0, x1 in g.BUNDLES:
        ax.add_patch(plt.Rectangle((x0, Zh), x1 - x0, g.BUNDLE_DEPTH, fill=False, ec="w" if n != "EVAP" else "lime",
                                   lw=0.8, zorder=4))
    ax.set_aspect("equal"); ax.set_xlabel("x, m (gas flow direction)"); ax.set_ylabel("z, m")
    ax.set_xlim(poly[:, 0].min() - 0.5, poly[:, 0].max() + 0.5); ax.set_ylim(poly[:, 1].min() - 0.5, poly[:, 1].max() + 0.5)


def clipped_contour(ax, F, lev, cmap):
    cs = ax.contourf(GX, GZ, np.clip(F, lev[0], lev[-1] - 1e-6), lev, cmap=cmap)
    patch = PathPatch(path, transform=ax.transData, fc="none", ec="none")
    ax.add_patch(patch)
    cs.set_clip_path(patch)
    return cs


probes = S.get("probes", {})
# ---------------------------------------------------------------- longitudinal views
fT, fU = grid(T[sel]), grid(np.linalg.norm(U[sel], axis=1))
fux, fuz = grid(U[sel, 0]), grid(U[sel, 2])
panels = 3 if P is not None else 2
fig, axes = plt.subplots(1, panels, figsize=(8.5 * panels, 10))
tl = np.linspace(min(250, np.floor(T.min() / 10) * 10), 760, 52)
cs = clipped_contour(axes[0], fT, tl, "inferno")
plt.colorbar(cs, ax=axes[0], label="T, °C", shrink=0.7, pad=0.01)
frame(axes[0])
for i, (n, xt) in enumerate(zip(("SH1", "SH2", "SH3", "SH4"), TC_X)):
    sim = probes.get(f"tc_{n}")
    axes[0].plot(xt, TC_Z, "o", ms=7, mfc="cyan", mec="k", zorder=6)
    if sim is not None:
        axes[0].annotate(f"TC before {STAGE[n]}\nSIM {sim:.0f}\nDCS {DCS_TC[n]:.0f}\nΔ {sim - DCS_TC[n]:+.0f} K",
                         (xt, TC_Z), (5.5 + 5.2 * i, Zc + 3.0), fontsize=7.5, ha="center",
                         va="bottom", arrowprops=dict(arrowstyle="-", color="0.3", lw=0.7),
                         bbox=dict(fc="w", ec="0.6", lw=0.5, alpha=0.9), zorder=7)
ob = S.get("T_out_patch")
axes[0].annotate(f"outlet (mixed)\nSIM {ob:.0f}\nDCS {DCS_OUT:.0f}\nΔ {ob - DCS_OUT:+.0f} K", (g.X_OUT + 6, (g.Z_OUT_BOT + g.Z_OUT_TOP) / 2),
                 (g.X_OUT + 4, g.Z_OUT_BOT - 5), fontsize=7.5, ha="center", arrowprops=dict(arrowstyle="-", lw=0.7),
                 bbox=dict(fc="w", ec="0.6", lw=0.5), zorder=7)
# 'vertical path' thermocouple (Ed 16.12, plan drawing): mid-depth, east side wall, 1.2 m insertion, height unknown
SH_DEP = 1.2
shz = np.arange(20, 34.1, 1.0)
shT = [T[np.argmin((x - g.SHAFT / 2) ** 2 + (y - (g.W / 2 - SH_DEP)) ** 2 + (z - zz) ** 2)] for zz in shz]
axes[0].plot([g.SHAFT / 2] * 2, [shz[0], shz[-1]], "-", color="cyan", lw=5, solid_capstyle="round", zorder=6)
axes[0].plot([g.SHAFT / 2] * 2, [shz[0], shz[-1]], "-", color="k", lw=0.8, zorder=6)
dsh = float(info.get("dcs_shaft", "nan"))
axes[0].annotate(f"TC 'vertical path'\n(east wall, 1.2 m in,\nheight unknown: z 20–34)\nSIM {min(shT):.0f}–{max(shT):.0f}\nDCS {dsh:.0f}\n"
                 f"Δ {min(shT) - dsh:+.0f}…{max(shT) - dsh:+.0f} K", (g.SHAFT / 2, 27), (-3.2, 25), fontsize=7.5,
                 ha="center", va="center", arrowprops=dict(arrowstyle="-", color="0.3", lw=0.7),
                 bbox=dict(fc="w", ec="0.6", lw=0.5, alpha=0.9), zorder=7)
axes[0].set_title("T, °C — thermocouples SIM vs DCS 09.12", fontsize=10)

cs = clipped_contour(axes[1], fU, np.linspace(0, 20, 41), "viridis")
plt.colorbar(cs, ax=axes[1], label="|U|, m/s", shrink=0.7, pad=0.01)
sp = axes[1].streamplot(gx, gz, fux.filled(np.nan), fuz.filled(np.nan), density=2.6, color="w", linewidth=0.55,
                        arrowsize=0.7)
frame(axes[1])
axes[1].set_title("|U| and streamlines (in-plane)", fontsize=10)
if P is not None:
    fP = grid(P[sel])
    lo, hi = np.percentile(P[sel], 1), np.percentile(P[sel], 99)
    cs = clipped_contour(axes[2], fP, np.linspace(lo, hi + 1e-6, 41), "coolwarm")
    plt.colorbar(cs, ax=axes[2], label="p_rgh, Pa", shrink=0.7, pad=0.01)
    frame(axes[2])
    axes[2].set_title("p_rgh (hydrostatics removed), Pa", fontsize=10)
fig.suptitle(f"{TITLE}: longitudinal section at mid-width ({'time-averaged' if a.mean else 'time ' + t.name}, "
             f"{len(C):,} cells)", fontsize=12)
fig.tight_layout()
fig.savefig(case / f"iv_long{sfx}.png", dpi=110)
plt.close(fig)

# ---------------------------------------------------------------- DCS vs SIM
series = [("DCS 09.12", None, "k")]
if R:
    series.append((RLAB, R, "tab:orange"))
series.append((TITLE, S, "tab:blue"))


def tc_vals(d):
    return [d["probes"].get(f"tc_{n}", np.nan) for n in ("SH1", "SH2", "SH3", "SH4")] + [d["T_out_patch"]]


def steam_vals(d):
    s = d["steam"]
    return [s["SH4"][0], s["SH4"][1], s["SH3"][1], s["SH2"][1], s["SH1"][1]]


def dp_read(d):
    # model dp = static p(inlet) - p(outlet) (hot column inside); taps at inlet/outlet heights (dz 25.6 m):
    # transmitter at the top with cold-air impulse lines / gauge sensors add rho_air*g*dz ~ 308 Pa
    return {"absolute": d["dp_Pa"], "gauge / impulse line": d["dp_Pa"] + 308}


fig, axs = plt.subplots(2, 2, figsize=(15, 10))
ax = axs[0, 0]
labs = ["TC before\nSH IIIb", "TC before\nSH IIIa", "TC before\nSH II", "TC before\nSH I", "outlet\n(mixed)"]
xs = np.arange(5)
ax.plot(xs, [DCS_TC[n] for n in ("SH1", "SH2", "SH3", "SH4")] + [DCS_OUT], "ks-", lw=2, label="DCS 09.12")
for lab, d, c in series[1:]:
    v = tc_vals(d)
    ax.plot(xs, v, "o-", color=c, label=lab)
    for xi, vi in zip(xs, v):
        ax.text(xi, vi + 6, f"{vi:.0f}", ha="center", fontsize=8, color=c)
ax.set_xticks(xs, labs, fontsize=8); ax.set_ylabel("gas T, °C"); ax.grid(alpha=0.3); ax.legend(fontsize=8)
ax.set_title("Gas: thermocouples 1.6 m below the ceiling, mid-width", fontsize=10)

ax = axs[0, 1]
labs = ["drum", "after SH I", "after SH II", "after SH IIIa", "after SH IIIb"]
ax.plot(xs, [DCS_STEAM[k] for k in ("in", "SH4", "SH3", "SH2", "SH1")], "ks-", lw=2, label="DCS 09.12 (II, IIIb by balance)")
for lab, d, c in series[1:]:
    v = steam_vals(d)
    ax.plot(xs, v, "o-", color=c, label=f"{lab}: {d.get('steam_out_kg_s', 0):.1f} kg/s out")
    for xi, vi in zip(xs, v):
        ax.text(xi, vi + 5, f"{vi:.0f}", ha="center", fontsize=8, color=c)
ax.set_xticks(xs, labs, fontsize=8); ax.set_ylabel("steam T, °C (before the next spray)"); ax.grid(alpha=0.3)
ax.legend(fontsize=8); ax.set_title("Steam temperatures", fontsize=10)

ax = axs[1, 0]
st = ["SH4", "SH3", "SH2", "SH1"]
w = 0.8 / len(series)
for i, (lab, d, c) in enumerate(series):
    v = [DCS_Q[n] for n in st] if d is None else [d["Q_MW"][n] for n in st]
    b = ax.bar(np.arange(4) + (i - (len(series) - 1) / 2) * w, v, w, color=c, label=f"{lab}: {sum(v):.2f} MW")
    ax.bar_label(b, fmt="%.2f", fontsize=7)
ax.set_xticks(np.arange(4), [STAGE[n] for n in st]); ax.set_ylabel("MW"); ax.legend(fontsize=8)
ax.set_title("Superheater stage heat", fontsize=10); ax.grid(alpha=0.3, axis="y")

ax = axs[1, 1]
cats = ["absolute", "gauge / impulse line"]
ax.axhline(DCS_DP["line"] / 100, color="k", ls="-", lw=2, label="DCS transmitter at the top (impulse lines) 5.5 mbar")
ax.axhspan(2.5, 3.0, color="0.8", label="DCS two sensors 2.5–3 mbar (type, accuracy unknown)")
for i, (lab, d, c) in enumerate(series[1:]):
    v = dp_read(d)
    b = ax.bar(np.arange(2) + (i - (len(series) - 2) / 2) * 0.35, [v[k] / 100 for k in cats], 0.35, color=c, label=lab)
    ax.bar_label(b, fmt="%.2f", fontsize=8)
ax.set_xticks(np.arange(2), ["SIM as absolute sensors", "SIM as gauge / impulse-line reading"])
ax.set_ylabel("mbar"); ax.legend(fontsize=7.5, loc="upper left"); ax.grid(alpha=0.3, axis="y")
ax.set_title("Boiler Δp inlet–outlet (taps assumed at model inlet/outlet heights, Δz 25.6 m)", fontsize=9)
fig.suptitle(f"DCS vs SIM — {TITLE}" + (f" (and {RLAB})" if R else ""), fontsize=12)
fig.tight_layout()
fig.savefig(case / f"iv_dcs{sfx}.png", dpi=110)
plt.close(fig)
print("done", case / f"iv_long{sfx}.png", case / f"iv_dcs{sfx}.png")
