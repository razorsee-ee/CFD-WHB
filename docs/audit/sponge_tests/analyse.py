"""Read a sponge test case (latest time, ascii) and compare with 1-D analytic expectations.

    python3 analyse.py CASE [CASE ...]           -> one line per case (json in CASE/result.json)
"""
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

R_UNIV = 8314.0


def latest(case):
    ts = [p for p in case.iterdir() if p.is_dir() and re.fullmatch(r"[0-9.e+-]+", p.name) and p.name != "0"]
    return max(ts, key=lambda p: float(p.name))


def read_field(path, n=None):
    txt = path.read_text()
    m = re.search(r"internalField\s+uniform\s+(\(([^)]*)\)|[^;]+);", txt)
    if m:
        if m.group(2) is not None:
            v = np.array([float(x) for x in m.group(2).split()])
            return np.tile(v, (n, 1))
        return np.full(n, float(m.group(1)))
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*\n?(\d+)\s*\n?\(", txt)
    kind, cnt = m.group(1), int(m.group(2))
    body = txt[m.end():]
    if kind == "scalar":
        return np.array([float(x) for x in body.split(None, cnt)[:cnt]])
    vals = re.findall(r"\(([^()]+)\)", body[: body.find("\n)\n") + 3] if "\n)\n" in body else body)[:cnt]
    return np.array([[float(x) for x in v.split()] for v in vals])


def load(case):
    case = Path(case)
    t = latest(case)
    V = read_field(t / "Vc")
    n = len(V)
    d = {"V": V, "C": np.c_[read_field(t / "Ccx", n), read_field(t / "Ccz", n)],
         "U": read_field(t / "U", n), "T": read_field(t / "T", n), "p": read_field(t / "p", n)}
    for f in ("nut", "k"):
        if (t / f).exists():
            d[f] = read_field(t / f, n)
    d["cfg"] = json.load(open(case / "sponge.json"))
    d["case"] = case.name
    return d


def htc(cfg, u):
    tab = np.array(cfg["table"])
    return np.interp(u, tab[:, 0], tab[:, 1])


def column_mean(d, x, field):
    """Mass-flux weighted mean of a field over the cell column nearest to x."""
    xs = np.unique(np.round(d["C"][:, 0], 6))
    xc = xs[np.argmin(abs(xs - x))]
    m = abs(d["C"][:, 0] - xc) < 1e-6
    rho = d["p"][m] * d["cfg"]["M"] / (R_UNIV * d["T"][m])
    w = rho * d["U"][m, 0] * d["V"][m]          # uniform dx in a column -> V ~ dz
    return float((w * field[m]).sum() / w.sum()), float((rho * d["U"][m, 0] * d["V"][m]).sum())


def analyse(case):
    d = load(case)
    c = d["cfg"]
    x0, x1, zb = c["x0"], c["x1"], c["zb"]
    C, U, T, V = d["C"], d["U"], d["T"], d["V"]
    umag = np.linalg.norm(U, axis=1)
    zone = (C[:, 0] > x0) & (C[:, 0] < x1) & (C[:, 1] > zb)
    # heat removed by the fvModel, as the solver applies it (htc(|U|) Av (T - Ta) V); per 0.1 m depth (y)
    q_fv = float((htc(c, umag[zone]) * c["Av"] * (T[zone] - c["Ta"]) * V[zone]).sum())
    # energy balance between columns well before and after the zone
    Tin, _ = column_mean(d, x0 - 0.5, T)
    Tout, _ = column_mean(d, x1 + 1.0, T)
    rho_in = 111800 * c["M"] / (R_UNIV * c["tin"])
    mdot_in = rho_in * c["u"] * math.cos(math.radians(c.get("angle", 0))) * c["H"] * 0.1
    q_bal = mdot_in * c["cp"] * (Tin - Tout)
    # 1-D analytic (plug flow over the zone height) with htc at the mean superficial velocity in the zone
    H, depth = c["H"], 0.1
    Vzone_geo = c["L"] * (H - zb) * depth
    u_z = float((umag[zone] * V[zone]).sum() / V[zone].sum())
    G = rho_in * c["u"] * (H - zb) * depth if zb == 0 else None
    res = {"case": d["case"], "Q_fv_W": q_fv, "Q_balance_W": q_bal, "Tin": Tin, "Tout": Tout,
           "u_zone": u_z, "zone_volume_ratio": float(V[zone].sum() / Vzone_geo)}
    if zb == 0:
        # velocity implied by the mass flux (what a 1-D bundle would see), vs the cell-centre |U| the fvModel uses
        rho_c = d["p"][zone] * c["M"] / (R_UNIV * T[zone])
        u_flux = float(np.mean(G / (rho_c * (H - zb) * depth)))
        res["u_flux"] = u_flux
        res["u_cell_min"], res["u_cell_max"] = float(umag[zone].min()), float(umag[zone].max())
        res["Q_fv_at_uflux_W"] = float((htc(c, u_flux) * c["Av"] * (T[zone] - c["Ta"]) * V[zone]).sum())
        res["n_zone_cells"] = int(zone.sum())
        ntu = float(htc(c, u_flux)) * c["Av"] * Vzone_geo / (G * c["cp"])
        res["NTU"] = ntu
        res["Q_analytic_W"] = G * c["cp"] * (c["tin"] - c["Ta"]) * (1 - math.exp(-ntu))
        # pressure drop: cells just before / after the zone (p, minus the dynamic-pressure change)
        pin, _ = column_mean(d, x0 - 0.3, d["p"])
        pout, _ = column_mean(d, x1 + 0.3, d["p"])
        rho_z = 111800 * c["M"] / (R_UNIV * float(T[zone].mean()))
        res["dp_cfd"] = pin - pout
        res["dp_expected"] = 0.5 * rho_z * c["fx"] * c["L"] * u_flux ** 2
    else:
        # split between the zone (z > zb) and the gap below, at the zone mid-length
        xm = 0.5 * (x0 + x1)
        xs = np.unique(np.round(C[:, 0], 6))
        xc = xs[np.argmin(abs(xs - xm))]
        col = abs(C[:, 0] - xc) < 1e-6
        rho = d["p"] * c["M"] / (R_UNIV * T)
        flux = rho * U[:, 0] * V
        res["frac_zone"] = float(flux[col & (C[:, 1] > zb)].sum() / flux[col].sum())
        res["u_gap"] = float(U[col & (C[:, 1] < zb), 0].mean())
        res["u_zone_x"] = float(U[col & (C[:, 1] > zb), 0].mean())
        res["w_zone_mean"] = float((U[zone, 2] * V[zone]).sum() / V[zone].sum())
        pin, _ = column_mean(d, x0 - 0.3, d["p"])
        pout, _ = column_mean(d, x1 + 0.3, d["p"])
        res["dp_cfd"] = pin - pout
        if "nut" in d:
            nu = 3.89e-5 / rho
            res["nut_over_nu_zone"] = float(np.mean(d["nut"][zone] / nu[zone]))
            res["nut_over_nu_gap"] = float(np.mean(d["nut"][col & (C[:, 1] < zb)] / nu[col & (C[:, 1] < zb)]))
    json.dump(res, open(Path(case) / "result.json", "w"), indent=1)
    return res


if __name__ == "__main__":
    for c in sys.argv[1:]:
        r = analyse(c)
        print(" ".join(f"{k}={v:.4g}" if isinstance(v, float) else f"{k}={v}" for k, v in r.items()))
