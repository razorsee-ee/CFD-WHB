"""One-way particle tracking in a frozen steady gas field (VTK from foamToVTK), for dust-zone maps and the
fraction of each size leaving through the vortex finders. Drag: Schiller-Naumann, exact exponential update;
gravity. Wall hit: particle stays, takes 0.3 x local gas velocity (slides along the wall with the gas).
Removed when: in a cyclone below z 45 (captured: the wall strand carries it to the dipleg), inside an outlet pipe
above the roof (escaped to the WHB), or back at the furnace cut z 47.3 (fell back). No particle-particle effects: the dense wall strand is only in the gas damping model.
Turbulent dispersion (DISP=1, default): discrete random walk, u' = N(0,1) sqrt(2k/3), eddy life 2 T_L, T_L = 1.67/omega
(k-omega form of 0.15 k/eps), cut by the eddy-crossing time. Without it, particles near the cut size circle for ever on
"equilibrium orbits" of the steady field (the hanging dots).
Wall contact (12.12): the particle joins the dense wall layer: its tangential velocity becomes STRAND_F x the gas
velocity 0.15 m off the wall, and on the cyclone body/cone wall the strand also slides down at STRAND_V m/s
(600 t/h per cyclone go down the wall). Roof and vortex-finder outside: no slide, the particle creeps with the gas.
Gas field: one VTK, or several (comma-separated list or a directory of *.vtk sorted by name) from a transient run,
switched every SNAP_DT s and looped (frozen-frame approximation of the unsteady flow).
Usage: python3 -I track_particles.py VTK_VOLUME|DIR|a.vtk,b.vtk OUTDIR [N_PER_SIZE] [T_END]"""
import sys, os, math, time, glob
import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy
src, out = sys.argv[1], sys.argv[2]
NPS = int(sys.argv[3]) if len(sys.argv) > 3 else 600
T_END = float(sys.argv[4]) if len(sys.argv) > 4 else 12.0
os.makedirs(out, exist_ok=True)
RHO_G, MU, RHO_P, G = 0.366, 3.89e-5, 2500.0, np.array([0, 0, -9.81])
SIZES = np.array([10, 20, 30, 40, 50, 75, 100, 150]) * 1e-6
DT, SAMPLE = 0.003, 0.05
MU_T = float(os.environ.get("KEEP_T", 0.7))   # fraction of tangential velocity kept at a wall hit
DISP = int(os.environ.get("DISP", 1))
STRAND_F = float(os.environ.get("STRAND_F", 0.5))   # wall-layer tangential speed / gas speed near the wall
STRAND_V = float(os.environ.get("STRAND_V", 1.0))   # downward slide of the wall strand, m/s
SNAP_DT = float(os.environ.get("SNAP_DT", 0.1))
import re
SRCS = sorted(glob.glob(os.path.join(src, "*.vtk")), key=lambda f: int((re.findall(r"(\d+)\.vtk$", f) or ["0"])[0])) \
    if os.path.isdir(src) else src.split(",")
T_SKIP = int(os.environ.get("SKIP_FIRST", 0)); SRCS = SRCS[T_SKIP:]
print(f"{len(SRCS)} gas field(s), switched every {SNAP_DT} s" if len(SRCS) > 1 else f"gas field {SRCS[0]}", flush=True)
probe = None; cur = -1; HAS_K = False
def load(f):
    global probe, HAS_K
    r = vtk.vtkUnstructuredGridReader() if f.endswith(".vtk") else vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(f); r.ReadAllVectorsOn(); r.ReadAllScalarsOn(); r.Update()
    c2p = vtk.vtkCellDataToPointData(); c2p.SetInputData(r.GetOutput()); c2p.Update(); mesh = c2p.GetOutput()
    loc = vtk.vtkStaticCellLocator(); loc.SetDataSet(mesh); loc.BuildLocator()
    strat = vtk.vtkCellLocatorStrategy(); strat.SetCellLocator(loc)
    probe = vtk.vtkProbeFilter(); probe.SetSourceData(mesh); probe.SetFindCellStrategy(strat); probe.PassPointArraysOff()
    probe._keep = (r, c2p, mesh, loc, strat)
    HAS_K = mesh.GetPointData().GetArray("k") is not None and mesh.GetPointData().GetArray("omega") is not None
def set_time(t):
    global cur
    i = int(t / SNAP_DT) % len(SRCS) if len(SRCS) > 1 else 0
    if i != cur: load(SRCS[i]); cur = i
set_time(0.0)
if DISP and not HAS_K: print("no k/omega in the VTK: dispersion off"); DISP = 0
def sample(P, turb=False):
    pd = vtk.vtkPolyData(); pts = vtk.vtkPoints(); pts.SetData(numpy_to_vtk(np.ascontiguousarray(P), deep=1)); pd.SetPoints(pts)
    probe.SetInputData(pd); probe.Update(); o = probe.GetOutput()
    U = vtk_to_numpy(o.GetPointData().GetArray("U")); ok = vtk_to_numpy(o.GetPointData().GetArray(probe.GetValidPointMaskArrayName())).astype(bool)
    if turb:
        return U, ok, vtk_to_numpy(o.GetPointData().GetArray("k")).copy(), vtk_to_numpy(o.GetPointData().GetArray("omega")).copy()
    return U, ok
Y_M = 0.215 + 6.079 / 2; AX = np.array([[0.0, 0.0], [0.0, 2 * Y_M]]); F = np.array([9.15, Y_M])
ang = math.radians(51.0); NOUT = np.array([-math.cos(ang), 0, -math.sin(ang)])
rng = np.random.default_rng(1)
n = NPS * len(SIZES); d = np.repeat(SIZES, NPS)
rr = 3.1 * np.sqrt(rng.random(n)); th = 2 * math.pi * rng.random(n)
P = np.c_[F[0] + rr * np.cos(th), F[1] + rr * np.sin(th), np.full(n, 47.3)]
WIN = os.environ.get("WINDOW")                     # stand-alone cyclone: seed on the furnace window plane
if WIN:
    Wd = np.load(WIN); u = rng.random(n); zz = Wd["z0"] + 0.05 + (Wd["z1"] - Wd["z0"] - 0.1) * rng.random(n)
    xy = Wd["P_out"] + (0.03 + 0.94 * u)[:, None] * (Wd["P_in"] - Wd["P_out"]) - 0.05 * Wd["nw"][:2]
    P = np.c_[xy, zz]
U0, ok = sample(P); V = U0.copy()
up = np.zeros((n, 3)); te = np.zeros(n)          # random-walk velocity and remaining eddy time
Z_CONE0, Z_ROOF = 42.081, 56.079                  # cyclone cone start and roof (cyclone_geom.py)
state = np.zeros(n, int)     # 0 alive, 1 captured (dipleg), 2 escaped (WHB), 3 fell back to the furnace
cyc = np.full(n, -1)          # which cyclone the particle entered (0 HC, 1 RC)
tau0 = RHO_P * d ** 2 / (18 * MU)
p_out = None
grid_lo, grid_h = np.array([-20.5, -3.0, 41.5]), 0.25
shape = tuple(np.ceil((np.array([13.0, 9.6, 63.0]) - grid_lo) / grid_h).astype(int))
dens = np.zeros((len(SIZES),) + shape, np.float32)
REC = int(os.environ.get("REC", 0))            # record trajectories of the first REC particles of each size
rec_i = np.concatenate([np.arange(i * NPS, i * NPS + REC) for i in range(len(SIZES))]) if REC else np.array([], int)
FR = float(os.environ.get("FRAMES", 0)); frames = []; fstate = []
traj = []; snaps = {}; SNAP_T = [0.5, 1, 2, 4, 8, 15]
t, k, t0 = 0.0, 0, time.time()
while t < T_END and (state == 0).any():
    a = state == 0
    set_time(t)
    if DISP:
        Ug, okg, kg, omg = sample(P[a], True)
        ia = np.where(a)[0]; sig = np.sqrt(2.0 / 3.0 * np.maximum(kg, 0.0))
        tau_e = 2.0 * 1.67 / np.maximum(omg, 1e-3)
        slip0 = np.linalg.norm(Ug + up[ia] - V[ia], axis=1)
        tau_p = tau0[a] / (1 + 0.15 * (RHO_G * slip0 * d[a] / MU) ** 0.687)
        ren = te[ia] <= 0
        if ren.any():
            up[ia[ren]] = rng.standard_normal((ren.sum(), 3)) * sig[ren, None]
            L_e = tau_e[ren] * sig[ren]; arg = 1.0 - L_e / np.maximum(tau_p[ren] * slip0[ren], 1e-12)
            cross = np.where(arg > 1e-6, -tau_p[ren] * np.log(np.maximum(arg, 1e-6)), np.inf)   # eddy-crossing time
            te[ia[ren]] = np.minimum(tau_e[ren], cross)
        te[ia] -= DT
        Ug = Ug + up[ia]
    else:
        Ug, okg = sample(P[a])
    slip = np.linalg.norm(Ug - V[a], axis=1); Re = RHO_G * slip * d[a] / MU
    tau = tau0[a] / (1 + 0.15 * Re ** 0.687)
    e = np.exp(-DT / tau)[:, None]
    Vn = Ug + (V[a] - Ug) * e + G * (tau[:, None] * (1 - e))
    Pn = P[a] + 0.5 * (V[a] + Vn) * DT
    Un, okn = sample(Pn)
    idx = np.where(a)[0]
    # removal tests on the new position
    rc = np.minimum(np.hypot(Pn[:, 0] - AX[0, 0], Pn[:, 1] - AX[0, 1]), np.hypot(Pn[:, 0] - AX[1, 0], Pn[:, 1] - AX[1, 1]))
    inc = rc < 2.6
    capt = inc & (Pn[:, 2] < 45.0)                                       # reached the lower cone: the wall strand takes it down
    inpipe = (np.minimum(np.hypot(Pn[:, 0] + 0.10, Pn[:, 1] - 0.215), np.hypot(Pn[:, 0] + 0.10, Pn[:, 1] - (2 * Y_M - 0.215))) < 1.1) & (Pn[:, 2] > 56.6)
    esc = inpipe | ((~okn) & (Pn[:, 2] < 45.5) & (Pn[:, 0] < -15.0))
    back = (Pn[:, 2] < 47.3) & (np.hypot(Pn[:, 0] - F[0], Pn[:, 1] - F[1]) < 3.4) & (t > 0.2)   # fell back to the furnace
    if WIN:                                                              # stand-alone cyclone: left back through the inlet window
        back = (~okn) & (((Pn[:, :2] - Wd['P_out']) @ Wd['nw'][:2]) > -0.01) & (t > 0.2)
    capt &= ~esc; back &= ~(capt | esc)
    wall = (~okn) & ~(capt | esc | back)
    okn = okn & ~(capt | esc | back)
    state[idx[capt]] = 1; state[idx[esc]] = 2; state[idx[back]] = 3
    mv = okn
    P[idx[mv]] = Pn[mv]; V[idx[mv]] = Vn[mv]
    if wall.any():   # rebound: wall normal from which of 6 short probes leave the domain, e = 0.3, friction 0.3
        iw = np.where(wall)[0]; Pw = P[idx[iw]]
        nrm = np.zeros((len(iw), 3))
        for e3 in np.eye(3):
            for sgn in (1, -1):
                _, okp = sample(Pw + sgn * 0.12 * e3); nrm[~okp] += sgn * e3
        nn = np.linalg.norm(nrm, axis=1); nrm[nn > 0] /= nn[nn > 0, None]
        Vw = Vn[iw]; vn = np.sum(Vw * nrm, 1)
        Ui, oki = sample(Pw - 0.15 * nrm)                     # gas just outside the wall layer
        Ui[~oki] = 0.0
        Vtg = Ui - np.sum(Ui * nrm, 1)[:, None] * nrm
        Vr = STRAND_F * Vtg - 0.3 * np.maximum(vn, 0)[:, None] * nrm + np.minimum(vn, 0)[:, None] * nrm
        # cyclone body / cone wall (outer wall, normal pointing away from the axis): the strand slides down
        ci = np.argmin(np.c_[np.hypot(Pw[:, 0] - AX[0, 0], Pw[:, 1] - AX[0, 1]), np.hypot(Pw[:, 0] - AX[1, 0], Pw[:, 1] - AX[1, 1])], 1)
        rad = np.c_[Pw[:, 0] - AX[ci, 0], Pw[:, 1] - AX[ci, 1], np.zeros(len(iw))]
        rn = np.linalg.norm(rad, axis=1); rad /= np.maximum(rn, 1e-6)[:, None]
        body = (rn > 0.5) & (rn < 2.62) & (Pw[:, 2] > Z_CONE0) & (Pw[:, 2] < Z_ROOF - 0.1) & (np.sum(nrm * rad, 1) > 0.5)
        dn = np.array([0, 0, -1.0]) - nrm[:, 2:3] * nrm; dn /= np.maximum(np.linalg.norm(dn, axis=1), 1e-6)[:, None]
        Vr[body] += STRAND_V * dn[body]
        Pr = Pw + Vr * DT
        _, okr = sample(Pr)
        if (~okr).any():                                       # still outside: push back inside along the normal
            Pr[~okr] = Pw[~okr] - 0.03 * nrm[~okr]; _, ok2 = sample(Pr[~okr]); okr[~okr] = ok2
        P[idx[iw[okr]]] = Pr[okr]; V[idx[iw]] = Vr; te[idx[iw]] = 0.0
    # cyclone entry
    for c in (0, 1):
        inside = (np.hypot(P[idx, 0] - AX[c, 0], P[idx, 1] - AX[c, 1]) < 2.5) & (P[idx, 2] < 56.0) & (cyc[idx] < 0)
        cyc[idx[inside]] = c
    t += DT; k += 1
    if REC and k % 3 == 0:
        traj.append(np.where((state[rec_i] == 0)[:, None], P[rec_i], np.nan).astype(np.float32))
    if FR and k % max(1, int(round(FR / DT))) == 0:
        frames.append(np.where((state == 0)[:, None], P, np.nan).astype(np.float32)); fstate.append(state.astype(np.int8))
    for ts in SNAP_T:
        if ts not in snaps and t >= ts: snaps[ts] = (P.copy(), state.copy())
    if t > 0.5 and k % int(SAMPLE / DT) == 0:
        al = np.where(state == 0)[0]; ij = ((P[al] - grid_lo) / grid_h).astype(int)
        good = np.all((ij >= 0) & (ij < np.array(shape)), axis=1)
        s_i = np.searchsorted(SIZES, d[al[good]])
        np.add.at(dens, (s_i, ij[good, 0], ij[good, 1], ij[good, 2]), 1.0)
    if k % 200 == 0:
        print(f"t {t:5.2f}  alive {np.sum(state == 0)}  captured {np.sum(state == 1)}  escaped {np.sum(state == 2)}  back {np.sum(state == 3)}  ({time.time() - t0:.0f} s)", flush=True)
if FR: np.savez_compressed(os.path.join(out, "frames.npz"), frames=np.array(frames), state=np.array(fstate), d=d, dt=FR)
if REC: np.savez_compressed(os.path.join(out, "trajectories.npz"), traj=np.array(traj), d=d[rec_i], dt=3 * DT)
np.savez_compressed(os.path.join(out, "snapshots.npz"), **{f"P_{ts:g}": v[0] for ts, v in snaps.items()}, **{f"S_{ts:g}": v[1] for ts, v in snaps.items()}, d=d)
np.savez_compressed(os.path.join(out, "tracks_result.npz"), d=d, state=state, cyc=cyc, P=P, dens=dens, grid_lo=grid_lo, grid_h=grid_h, sizes=SIZES, t=t)
lines = ["size_um, n, captured_%, escaped_%, fell_back_%, still_inside_%, escaped_HC_%, escaped_RC_%"]
for s in SIZES:
    m = d == s; N = m.sum()
    f = [100 * np.mean(state[m] == j) for j in (1, 2, 3, 0)]
    eh = [100 * np.sum((state == 2) & m & (cyc == c)) / max(1, np.sum(m & (cyc == c))) for c in (0, 1)]
    lines.append(f"{s * 1e6:.0f}, {N}, " + ", ".join(f"{x:.1f}" for x in f + eh))
open(os.path.join(out, "grade.csv"), "w").write("\n".join(lines) + "\n"); print("\n".join(lines))
