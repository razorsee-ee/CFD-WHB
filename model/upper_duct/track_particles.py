"""One-way particle tracking in a frozen steady gas field (VTK from foamToVTK), for dust-zone maps and the
fraction of each size leaving through the vortex finders. Drag: Schiller-Naumann, exact exponential update;
gravity. Wall hit: particle stays, takes 0.3 x local gas velocity (slides along the wall with the gas).
Removed when: in a cyclone below z 45 (captured: the wall strand carries it to the dipleg), inside an outlet pipe
above the roof (escaped to the WHB), or back at the furnace cut z 47.3 (fell back). No particle-particle effects: the dense wall strand is only in the gas damping model.
Usage: python3 -I track_particles.py VTK_VOLUME OUTDIR [N_PER_SIZE] [T_END]"""
import sys, os, math, time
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
r = vtk.vtkUnstructuredGridReader() if src.endswith(".vtk") else vtk.vtkXMLUnstructuredGridReader()
r.SetFileName(src); r.ReadAllVectorsOn(); r.ReadAllScalarsOn(); r.Update()
c2p = vtk.vtkCellDataToPointData(); c2p.SetInputData(r.GetOutput()); c2p.Update(); mesh = c2p.GetOutput()
loc = vtk.vtkStaticCellLocator(); loc.SetDataSet(mesh); loc.BuildLocator()
strat = vtk.vtkCellLocatorStrategy(); strat.SetCellLocator(loc)
probe = vtk.vtkProbeFilter(); probe.SetSourceData(mesh); probe.SetFindCellStrategy(strat)
probe.PassPointArraysOff()
def sample(P):
    pd = vtk.vtkPolyData(); pts = vtk.vtkPoints(); pts.SetData(numpy_to_vtk(np.ascontiguousarray(P), deep=1)); pd.SetPoints(pts)
    probe.SetInputData(pd); probe.Update(); o = probe.GetOutput()
    U = vtk_to_numpy(o.GetPointData().GetArray("U")); ok = vtk_to_numpy(o.GetPointData().GetArray(probe.GetValidPointMaskArrayName())).astype(bool)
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
state = np.zeros(n, int)     # 0 alive, 1 captured (dipleg), 2 escaped (WHB), 3 fell back to the furnace
cyc = np.full(n, -1)          # which cyclone the particle entered (0 HC, 1 RC)
tau0 = RHO_P * d ** 2 / (18 * MU)
p_out = None
grid_lo, grid_h = np.array([-20.5, -3.0, 41.5]), 0.25
shape = tuple(np.ceil((np.array([13.0, 9.6, 63.0]) - grid_lo) / grid_h).astype(int))
dens = np.zeros((len(SIZES),) + shape, np.float32)
REC = int(os.environ.get("REC", 0))            # record trajectories of the first REC particles of each size
rec_i = np.concatenate([np.arange(i * NPS, i * NPS + REC) for i in range(len(SIZES))]) if REC else np.array([], int)
FR = float(os.environ.get("FRAMES", 0)); frames = []
traj = []; snaps = {}; SNAP_T = [0.5, 1, 2, 4, 8, 15]
t, k, t0 = 0.0, 0, time.time()
while t < T_END and (state == 0).any():
    a = state == 0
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
        Vt = Vw - vn[:, None] * nrm
        Vr = MU_T * Vt - 0.3 * np.maximum(vn, 0)[:, None] * nrm + np.minimum(vn, 0)[:, None] * nrm
        Pr = Pw + Vr * DT
        _, okr = sample(Pr)
        P[idx[iw[okr]]] = Pr[okr]; V[idx[iw]] = Vr
    # cyclone entry
    for c in (0, 1):
        inside = (np.hypot(P[idx, 0] - AX[c, 0], P[idx, 1] - AX[c, 1]) < 2.5) & (P[idx, 2] < 56.0) & (cyc[idx] < 0)
        cyc[idx[inside]] = c
    t += DT; k += 1
    if REC and k % 3 == 0:
        traj.append(np.where((state[rec_i] == 0)[:, None], P[rec_i], np.nan).astype(np.float32))
    if FR and k % max(1, int(round(FR / DT))) == 0:
        frames.append(np.where((state == 0)[:, None], P, np.nan).astype(np.float32))
    for ts in SNAP_T:
        if ts not in snaps and t >= ts: snaps[ts] = (P.copy(), state.copy())
    if t > 0.5 and k % int(SAMPLE / DT) == 0:
        al = np.where(state == 0)[0]; ij = ((P[al] - grid_lo) / grid_h).astype(int)
        good = np.all((ij >= 0) & (ij < np.array(shape)), axis=1)
        s_i = np.searchsorted(SIZES, d[al[good]])
        np.add.at(dens, (s_i, ij[good, 0], ij[good, 1], ij[good, 2]), 1.0)
    if k % 200 == 0:
        print(f"t {t:5.2f}  alive {np.sum(state == 0)}  captured {np.sum(state == 1)}  escaped {np.sum(state == 2)}  back {np.sum(state == 3)}  ({time.time() - t0:.0f} s)", flush=True)
if FR: np.savez_compressed(os.path.join(out, "frames.npz"), frames=np.array(frames), d=d, dt=FR)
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
