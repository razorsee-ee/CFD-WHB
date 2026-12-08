"""Ash settling risk from the latest written fields: gas velocity next to vanes / skirts and stagnant volume.

python model/ash_risk.py <case_dir> [...]   -> table; writes <case>/ash_risk.json

- Cut-out inserts (--cut_inserts): the cells next to the wall patch 'inserts' (all sides together).
- For each blockage zone (VANES, SKIRTS): cells outside the zone whose centre is within 0.4 m (x-z, same y layer) of a
  zone cell. Reported: mean |U| and the volume share with |U| < 3 and < 6 m/s, for all neighbours and for those on
  the upper side (above the zone cell: where falling ash lands on a sloping plate).
- Stagnant volume (blockage cells excluded): cells with |U| < 2 m/s in the gas path above the hoppers (z > Z_HOP) and in the ducts (m3), and
  the same in the hoppers for reference (hoppers are dead by design; ash there goes to the discharge).
"""
import json
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import geometry as g

D_NB = 0.4


def latest_time(case):
    ts = [p for p in case.iterdir() if p.is_dir() and re.fullmatch(r"[0-9.e+-]+", p.name) and float(p.name) > 0]
    return max(ts, key=lambda p: float(p.name))


def read_internal(path):
    txt = path.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"internalField\s+(uniform|nonuniform)", txt)
    body = txt[m.end():]
    m2 = re.search(r"(\d+)\s*\(", body)
    n = int(m2.group(1))
    body = body[m2.end():]
    if body.lstrip().startswith("("):
        return np.array([[float(x) for x in v.split()] for v in re.findall(r"\(([^()]+)\)", body)[:n]])
    return np.array([float(x) for x in body.split(")")[0].split()[:n]])


def read_labels(path):
    txt = path.read_text(encoding="utf-8", errors="replace")
    body = txt[txt.index("}") + 1:]
    m = re.search(r"(\d+)\s*\(", body)
    n = int(m.group(1))
    return [int(x) for x in body[m.end():].split(")")[0].split()[:n]]


def zones(case):
    txt = (case / "constant/polyMesh/cellZones").read_text(encoding="utf-8")
    return {m.group(1): np.array([int(x) for x in m.group(3).split()], dtype=int)
            for m in re.finditer(r"(\w+)\s*\{[^{}]*?cellLabels\s+List<label>\s+(\d+)\s*\(([^)]*)\)", txt, re.S)}


def stats(idx, Um, V):
    if len(idx) == 0:
        return None
    v = V[idx]
    return dict(n=int(len(idx)), U_mean=float((Um[idx] * v).sum() / v.sum()),
                lt3=float(v[Um[idx] < 3].sum() / v.sum()), lt6=float(v[Um[idx] < 6].sum() / v.sum()))


def analyse(case):
    t = latest_time(case)
    C, U, V = (read_internal(t / f) for f in ("C", "U", "Vc"))
    Um = np.linalg.norm(U, axis=1)
    Z = zones(case)
    res = {}
    for zn in ("VANES", "SKIRTS"):
        if zn not in Z:
            continue
        zc = Z[zn]
        inz = np.zeros(len(C), bool)
        inz[zc] = True
        # candidates near the zone's bounding box
        lo, hi = C[zc].min(0) - D_NB, C[zc].max(0) + D_NB
        cand = np.where(~inz & np.all((C >= lo) & (C <= hi), axis=1))[0]
        nb, up = [], []
        for i in cand:
            same = zc[np.abs(C[zc, 1] - C[i, 1]) < 1e-3]
            if len(same) == 0:
                continue
            d = np.hypot(C[same, 0] - C[i, 0], C[same, 2] - C[i, 2])
            k = d.argmin()
            if d[k] < D_NB:
                nb.append(i)
                if C[i, 2] > C[same[k], 2] + 1e-6:
                    up.append(i)
        res[zn] = dict(all=stats(np.array(nb, int), Um, V), upper=stats(np.array(up, int), Um, V))
    # cut-out inserts (wall patch 'inserts'): wall-adjacent cells, the side above = face normal pointing down
    bnd = (case / "constant/polyMesh/boundary").read_text(encoding="utf-8")
    m = re.search(r"inserts\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);", bnd, re.S)
    if m and int(m.group(1)) > 0:
        n0, s0 = int(m.group(1)), int(m.group(2))
        own = np.array(read_labels(case / "constant/polyMesh/owner")[s0:s0 + n0], dtype=int)
        cells = np.unique(own)
        # upper side: wall-adjacent cells whose centre is above the nearest insert face centre is not available
        # without face geometry; use cells above the insert's local z (neighbour cell in the same column)
        res["inserts"] = dict(all=stats(cells, Um, V), upper=None)
        duct = cells[C[cells, 2] > g.Z_CEIL]           # vanes in the ducts
        boil = cells[C[cells, 2] <= g.Z_CEIL]          # skirts / plates in the boiler and hoppers
        if len(duct) and len(boil):
            res["inserts_duct"] = dict(all=stats(duct, Um, V), upper=None)
            res["inserts_boiler"] = dict(all=stats(boil, Um, V), upper=None)
    gas = (C[:, 2] > g.Z_HOP)
    slow = Um < 2.0
    for zn in ("VANES", "SKIRTS"):      # blockage cells themselves are not gas volume
        if zn in Z:
            slow[Z[zn]] = False
    res["stagnant_gas_path_m3"] = float(V[gas & slow].sum())
    res["stagnant_hoppers_m3"] = float(V[~gas & slow].sum())
    (case / "ash_risk.json").write_text(json.dumps(res, indent=1))
    return res


print(f"{'case':16s} {'zone':7s} {'U near, m/s':>11s} {'<3 m/s':>7s} {'<6 m/s':>7s} | upper side: {'U':>5s} {'<3':>5s} {'<6':>5s}"
      f" | stagnant <2 m/s, m3: gas path / hoppers")
for c in sys.argv[1:]:
    r = analyse(Path(c))
    name = Path(c).name
    st = f"{r['stagnant_gas_path_m3']:.0f} / {r['stagnant_hoppers_m3']:.0f}"
    zs = [z for z in ("VANES", "SKIRTS", "inserts", "inserts_duct", "inserts_boiler") if z in r]
    if not zs:
        print(f"{name:16s} {'-':7s} {'':>11s} {'':>7s} {'':>7s} | {'':>24s} | {st}")
    for z in zs:
        a, u = r[z]["all"], r[z]["upper"]
        us = f"{u['U_mean']:5.1f} {u['lt3']:5.0%} {u['lt6']:5.0%}" if u else f"{'-':>17s}"
        print(f"{name:16s} {z[:14]:14s} {a['U_mean']:11.1f} {a['lt3']:7.0%} {a['lt6']:7.0%} | {'':12s}{us} | {st}")
