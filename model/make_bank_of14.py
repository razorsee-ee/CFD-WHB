"""Resolved 2D tube-bank case (OpenFOAM-14, incompressibleFluid) to check the bundle pressure drop of the
porous model against a CFD of the real tube arrangement.

    python model/make_bank_of14.py <dir> [--U0 5] [--T 670] [--bundle SH|EVAP] [--ncol 5]
                                         [--transient 0] [--deposit 0] [--np 8]

2D channel: x - gas flow, y - across (ncol transverse pitches S1, cyclic top/bottom = infinite array),
z - one cell thick (empty). Tubes d = 38 mm (+ 2*deposit), O-grid to the wall (y+ ~ 1, kOmegaSST).
SH: 12 tubes as 4 groups of 3 (pitch 60 in a group, 100 between groups); EVAP: 4 tubes, pitch 88.
Incompressible with constant gas properties at --T: no acoustics (the compressible attempts in
docs/CALIBRATION.md drifted and blew up). Pressure drop is measured two ways:
  - force on the tubes / channel cross-section (momentum balance, robust),
  - area-averaged p at the inlet minus outlet (p = 0), includes wake recovery in the tail.
Steady (SIMPLE, --transient 0) or transient (PIMPLE up to --transient seconds; start it from a
steady solution with --from <steady case> for a quicker start).
Results: postProcessing/{forces,pin}/..., summarised by model/bank_result.py.
"""
import argparse
import math
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import geometry as g

ap = argparse.ArgumentParser()
ap.add_argument("case")
ap.add_argument("--U0", type=float, default=5.0, help="superficial gas velocity upstream of the bundle, m/s")
ap.add_argument("--T", type=float, default=670.0, help="gas temperature, C (properties)")
ap.add_argument("--bundle", choices=["SH", "EVAP"], default="SH")
ap.add_argument("--ncol", type=int, default=4, help="tube columns (lanes) across, cyclic top/bottom; even: neighbouring gap jets flap in antiphase (docs/audit/bank_cfd_research.md)")
ap.add_argument("--deposit", type=float, default=0.0, help="deposit thickness, mm (uniform layer, or max of the wedge)")
ap.add_argument("--dep_shape", choices=["uniform", "wedge"], default="uniform",
                help="wedge: ash ridge on the windward side, thickness delta*(1 - phi/phi0) from the front "
                     "stagnation point (phi0 = --dep_angle), flanks scoured clean, plus a thinner lee ridge "
                     "--dep_rear * delta of the same shape")
ap.add_argument("--dep_rear", type=float, default=0.3, help="lee ridge / windward ridge thickness (wedge)")
ap.add_argument("--dep_angle", type=float, default=70.0, help="wedge half-angle phi0 around the stagnation point, deg")
ap.add_argument("--transient", type=float, default=0.0, help="transient run up to this time, s (0 = steady)")
ap.add_argument("--iters", type=int, default=3000, help="steady iterations")
ap.add_argument("--np", type=int, default=8)
ap.add_argument("--nt", type=int, default=24, help="cells per quarter of the circumference")
ap.add_argument("--nr", type=int, default=40, help="cells along the radius (tube wall -> box edge)")
ap.add_argument("--rad_grad", type=float, default=80.0, help="radial grading (box edge / wall cell); 80 with nr 40 -> first cell ~3e-5 m, y+ < 1")
ap.add_argument("--x_in", type=float, default=0.6, help="inlet length before the bundle, m")
ap.add_argument("--tail", type=float, default=1.5, help="outlet length behind the bundle, m")
ap.add_argument("--model", choices=["SST", "SSTLM", "laminar"], default="SST",
                help="kOmegaSST, kOmegaSSTLM (transition, Re 2-6e3 has laminar boundary layers), or none")
ap.add_argument("--laminar", action="store_true", help="same as --model laminar")
ap.add_argument("--nu", type=float, default=0.0, help="override the kinematic viscosity (e.g. to match a reference Re)")
ap.add_argument("--angle", type=float, default=1.0, help="inflow angle, deg (breaks the symmetry)")
a = ap.parse_args()

# Gas: same as the boiler model (make_case_of14.py, corrected properties)
P_ABS, M_GAS, MU = 111800.0, 28.0, 3.89e-5
RHO = P_ABS * M_GAS / (8314.0 * (a.T + 273.15))
NU = a.nu if a.nu > 0 else MU / RHO
if a.laminar:
    a.model = "laminar"
S1 = g.S_TRANS
R0 = g.D_TUBE / 2
DEP = a.deposit / 1000


def R(th):
    """Tube + deposit outline radius at angle th (rad, from +x = downstream)."""
    if a.dep_shape == "uniform":
        return R0 + DEP
    phi = abs(math.atan2(math.sin(th), math.cos(th)))       # 0 = lee stagnation, pi = windward
    f_front = max(0.0, 1 - (math.pi - phi) / math.radians(a.dep_angle))
    f_rear = max(0.0, 1 - phi / math.radians(a.dep_angle))
    return R0 + DEP * (f_front + a.dep_rear * f_rear)


_TH = [2 * math.pi * k / 720 for k in range(720)]
D = 2 * max(R(t) * abs(math.sin(t)) for t in _TH)          # width across the flow -> u_max
X_FRONT, X_REAR = R(math.pi), R(0.0)
DZ = 0.01

if a.bundle == "SH":   # 4 groups of 3 tubes, pitch 60 in a group, 100 between groups
    xc = [gi * 0.22 + k * 0.06 for gi in range(4) for k in range(3)]
else:                  # evaporator: 4 tubes at 88 mm pitch
    xc = [k * 0.088 for k in range(4)]
N = len(xc)
if min(b - a_ for a_, b in zip(xc, xc[1:])) - X_FRONT - X_REAR < 0.003:
    sys.exit(f"deposit {a.deposit} mm closes the gap between tubes (d {D * 1000:.0f} mm): not supported")
if S1 - D < 0.01:
    sys.exit("deposit closes the lanes")
BOX_MIN = min(0.03 + DEP, min(b - a_ for a_, b in zip(xc, xc[1:])) / 2)   # tightest O-grid box half-width
if max(X_FRONT, X_REAR) > BOX_MIN - 0.002:
    sys.exit("deposit reaches the O-grid box edge")

# boxes around the tubes: edges half-way between neighbouring tubes, but not farther than 0.03 + deposit
BOX = 0.03 + a.deposit / 1000
boxes = []
for i, x in enumerate(xc):
    left = min(BOX, (x - xc[i - 1]) / 2) if i > 0 else BOX
    right = min(BOX, (xc[i + 1] - x) / 2) if i < N - 1 else BOX
    boxes.append((x - left, x + right))
x0_b, x1_b = boxes[0][0], boxes[-1][1]

HDR = """/*--------------------------------*- C++ -*----------------------------------*\\
| OpenFOAM-14                                                                 |
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    format      ascii;
    class       {cls};
    object      {obj};
}}

"""
case = Path(a.case)
if case.exists():
    shutil.rmtree(case)
for d in ("0", "constant", "system"):
    (case / d).mkdir(parents=True)


def write(rel, body, cls="dictionary"):
    (case / rel).write_text(HDR.format(cls=cls, obj=Path(rel).name) + body + "\n", encoding="utf-8")


# ---------------------------------------------------------------- mesh (blockMesh, O-grid per tube)
verts, vid = [], {}
YO = 0.0   # column offset along y


def V(x, y, z):
    y = y + YO
    key = (round(x, 9), round(y, 9), round(z, 9))
    if key not in vid:
        vid[key] = len(verts)
        verts.append(key)
    return vid[key]


blocks, edges = [], []
patches = {"inlet": [], "outlet": [], "tubes": [], "sym": []}


def block(quad, n1, n2, grad, faces=None):
    """quad: 4 points (x, y) anticlockwise; x1 = p0->p1, x2 = p0->p3.
    faces: {patch_name: [side indices 0:p0p1 1:p1p2 2:p2p3 3:p3p0]}"""
    (ax, ay), (bx, by), (dx, dy) = quad[0], quad[1], quad[3]
    if (bx - ax) * (dy - ay) - (by - ay) * (dx - ax) < 0:
        raise ValueError("quad must be counter-clockwise")
    lo = [V(x, y, 0) for x, y in quad]
    hi = [V(x, y, DZ) for x, y in quad]
    blocks.append(f"    hex ({' '.join(map(str, lo + hi))}) ({n1} {n2} 1) simpleGrading {grad}")
    for pname, sides in (faces or {}).items():
        for s in sides:
            i, j = s, (s + 1) % 4
            patches[pname].append((lo[i], lo[j], hi[j], hi[i]))


n_t, n_r = a.nt, a.nr
# radial grading (box edge / wall cell size) so that the first cell is ~0.1 mm (y+ ~ 1 at 5-10 m/s)
L_rad = BOX * math.sqrt(2) - R0         # longest radial line (to the box corner)
rad_grad = a.rad_grad
DX_IO = S1 / 2 / n_t * 2                # inlet/outlet cell size ~ box edge cell size (along y)


def build_column():
    for (bl, br), x in zip(boxes, xc):
        yb, yt = -S1 / 2, S1 / 2
        def P(deg):
            t = math.radians(deg)
            return (x + R(t) * math.cos(t), R(t) * math.sin(t))
        C = {"c_ru": P(45), "c_lu": P(135), "c_ld": P(225), "c_rd": P(315),
             "b_ru": (br, yt), "b_lu": (bl, yt), "b_ld": (bl, yb), "b_rd": (br, yb)}
        quads = {"R": (C["c_rd"], C["c_ru"], C["b_ru"], C["b_rd"]),
                 "T": (C["c_ru"], C["c_lu"], C["b_lu"], C["b_ru"]),
                 "L": (C["c_lu"], C["c_ld"], C["b_ld"], C["b_lu"]),
                 "B": (C["c_ld"], C["c_rd"], C["b_rd"], C["b_ld"])}
        for k, (p0, p1, p2, p3) in quads.items():
            q = (p0, p3, p2, p1)        # x1 outwards, x2 along the arc
            faces = {"tubes": [3]}
            if k in ("T", "B"):
                faces["sym"] = [1]
            block(q, n_r, n_t, f"({rad_grad} 1 1)", faces=faces)
        for (p, q_), ang in (((C["c_rd"], C["c_ru"]), 0), ((C["c_ru"], C["c_lu"]), 90),
                             ((C["c_lu"], C["c_ld"]), 180), ((C["c_ld"], C["c_rd"]), 270)):
            if a.dep_shape == "uniform":
                mx, my = P(ang)
                for z in (0, DZ):
                    edges.append(f"    arc {V(p[0], p[1], z)} {V(q_[0], q_[1], z)} ({mx:.12g} {my + YO:.12g} {z:g})")
            else:
                for z in (0, DZ):
                    pts = " ".join(f"({px:.12g} {py + YO:.12g} {z:g})"
                                   for px, py in (P(ang - 45 + 90 * k / 16) for k in range(1, 16)))
                    edges.append(f"    spline {V(p[0], p[1], z)} {V(q_[0], q_[1], z)} ({pts})")
    for i in range(N - 1):                       # gaps between tube boxes
        g0, g1 = boxes[i][1], boxes[i + 1][0]
        if g1 - g0 > 1e-9:
            nx = max(2, round((g1 - g0) / DX_IO))
            block(((g0, -S1 / 2), (g1, -S1 / 2), (g1, S1 / 2), (g0, S1 / 2)), nx, n_t, "(1 1 1)",
                  faces={"sym": [0, 2]})
    n_in = max(10, round(a.x_in / 0.01))
    block(((x0_b - a.x_in, -S1 / 2), (x0_b, -S1 / 2), (x0_b, S1 / 2), (x0_b - a.x_in, S1 / 2)), n_in, n_t,
          "(0.2 1 1)", faces={"sym": [0, 2], "inlet": [3]})
    n_out = max(20, round(a.tail / 0.015))
    block(((x1_b, -S1 / 2), (x1_b + a.tail, -S1 / 2), (x1_b + a.tail, S1 / 2), (x1_b, S1 / 2)), n_out, n_t,
          "(8 1 1)", faces={"sym": [0, 2], "outlet": [1]})


for _j in range(a.ncol):
    YO = _j * S1
    build_column()
YO = 0.0

vt = "\n".join(f"    ({x:.12g} {y:.12g} {z:.12g})" for x, y, z in verts)
Y_TOP = (a.ncol - 0.5) * S1
patches["top"] = [f for f in patches["sym"] if abs(verts[f[0]][1] - Y_TOP) < 1e-6]
patches["bottom"] = [f for f in patches["sym"] if abs(verts[f[0]][1] + S1 / 2) < 1e-6]
del patches["sym"]
ptypes = {"inlet": "patch", "outlet": "patch", "tubes": "wall",
          "top": "cyclic;\n        neighbourPatch bottom", "bottom": "cyclic;\n        neighbourPatch top"}
bnd = []
for p, fl in patches.items():
    ff = "\n".join(f"            ({' '.join(map(str, f))})" for f in fl)
    bnd.append(f"    {p}\n    {{\n        type {ptypes[p]};\n        faces\n        (\n{ff}\n        );\n    }}")
write("system/blockMeshDict", f"""convertToMeters 1;
vertices
(
{vt}
);
blocks
(
{chr(10).join(blocks)}
);
edges
(
{chr(10).join(edges)}
);
boundary
(
{chr(10).join(bnd)}
);
defaultPatch {{ name frontAndBack; type empty; }}
""")

# ---------------------------------------------------------------- physics
write("constant/physicalProperties", f"viscosityModel  constant;\nnu {NU:.6g};\n")
if a.model == "laminar":
    write("constant/momentumTransport", "simulationType laminar;\nlaminar { model Stokes; viscosityModel Newtonian; }\n")
else:
    write("constant/momentumTransport", "simulationType RAS;\nRAS\n{\n    model "
          + ("kOmegaSST" if a.model == "SST" else "kOmegaSSTLM") + ";\n    turbulence on;\n    viscosityModel Newtonian;\n}\n")

k_in = 1.5 * (0.05 * a.U0) ** 2
om_in = math.sqrt(k_in) / (0.09 ** 0.25 * 0.01)
VY = a.U0 * math.tan(math.radians(a.angle))


def field(name, cls, dim, internal, inlet, outlet, wall):
    write(f"0/{name}", f"""dimensions {dim};
internalField {internal};
boundaryField
{{
    inlet {{ {inlet} }}
    outlet {{ {outlet} }}
    tubes {{ {wall} }}
    top {{ type cyclic; }}
    bottom {{ type cyclic; }}
    frontAndBack {{ type empty; }}
}}""", cls=cls)


field("U", "volVectorField", "[0 1 -1 0 0 0 0]", f"uniform ({a.U0} 0 0)",
      f"type fixedValue; value uniform ({a.U0} {VY:.5g} 0);",
      "type pressureInletOutletVelocity; value uniform (0 0 0);", "type noSlip;")
field("p", "volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0",
      "type zeroGradient;", "type fixedValue; value uniform 0;", "type zeroGradient;")
field("k", "volScalarField", "[0 2 -2 0 0 0 0]", f"uniform {k_in:.5g}",
      "type fixedValue; value $internalField;", "type inletOutlet; inletValue $internalField; value $internalField;",
      "type kLowReWallFunction; value uniform 1e-10;")
field("omega", "volScalarField", "[0 0 -1 0 0 0 0]", f"uniform {om_in:.5g}",
      "type fixedValue; value $internalField;", "type inletOutlet; inletValue $internalField; value $internalField;",
      "type omegaWallFunction; value $internalField;")
if a.model == "SSTLM":
    tu = 5.0   # inlet turbulence intensity, % (k_in)
    re_tt = 803.73 * (tu + 0.6067) ** -1.027      # Langtry-Menter correlation for the free-stream Re_theta_t
    field("ReThetat", "volScalarField", "[0 0 0 0 0 0 0]", f"uniform {re_tt:.4g}",
          "type fixedValue; value $internalField;", "type zeroGradient;", "type zeroGradient;")
    field("gammaInt", "volScalarField", "[0 0 0 0 0 0 0]", "uniform 1",
          "type fixedValue; value $internalField;", "type zeroGradient;", "type zeroGradient;")
field("nut", "volScalarField", "[0 2 -1 0 0 0 0]", "uniform 0",
      "type calculated; value uniform 0;", "type calculated; value uniform 0;",
      "type nutLowReWallFunction; value uniform 0;")

if a.transient > 0:
    ctrl = (f"endTime {a.transient};\ndeltaT 1e-5;\nadjustTimeStep yes;\nmaxCo 1.5;\nmaxDeltaT 1e-3;\n"
            f"writeControl adjustableRunTime;\nwriteInterval {a.transient / 10:g};\npurgeWrite 2;")
    wctl = "writeControl timeStep; writeInterval 5;"
else:
    ctrl = f"endTime {a.iters};\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval {a.iters};\npurgeWrite 1;"
    wctl = "writeControl timeStep; writeInterval 10;"
write("system/controlDict", f"""solver incompressibleFluid;
startFrom latestTime;
startTime 0;
stopAt endTime;
{ctrl}
writeFormat binary;
runTimeModifiable true;
functions
{{
    #includeFunc residuals(p, U, k, omega)
    forces
    {{
        type forces; libs ("libforces.so");
        patches (tubes); rho rhoInf; rhoInf {RHO:.6g}; CofR (0 0 0);
        {wctl} log false;
    }}
    pin
    {{
        type surfaceFieldValue; libs ("libfieldFunctionObjects.so");
        {wctl} log false; writeFields false;
        select patch; patch inlet; operation areaAverage; fields (p);
    }}
    yPlus {{ type yPlus; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }}
}}
""")
steady = a.transient == 0
write("system/fvSchemes", f"""ddtSchemes {{ default {'steadyState' if steady else 'backward'}; }}
gradSchemes {{ default Gauss linear; limited cellLimited Gauss linear 1; grad(U) $limited; grad(k) $limited; grad(omega) $limited; }}
divSchemes
{{
    default none;
    div(phi,U) {'bounded ' if steady else ''}Gauss linearUpwind limited;
    div(phi,k) {'bounded ' if steady else ''}Gauss limitedLinear 1;
    div(phi,omega) {'bounded ' if steady else ''}Gauss limitedLinear 1;
    div(phi,gammaInt) {'bounded ' if steady else ''}Gauss linearUpwind grad;
    div(phi,ReThetat) {'bounded ' if steady else ''}Gauss linearUpwind grad;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}}
laplacianSchemes {{ default Gauss linear corrected; }}
interpolationSchemes {{ default linear; }}
snGradSchemes {{ default corrected; }}
wallDist {{ method meshWave; }}
""")
write("system/fvSolution", """solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.05; }
    pFinal { $p; relTol 0; }
    "(U|k|omega|gammaInt|ReThetat)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0.1; }
    "(U|k|omega|gammaInt|ReThetat)Final" { $U; relTol 0; }
}
""" + ("""SIMPLE
{
    nNonOrthogonalCorrectors 1;
    consistent yes;
}
relaxationFactors { equations { U 0.7; ".*" 0.7; } }
""" if steady else """PIMPLE
{
    momentumPredictor yes;
    nOuterCorrectors 1;
    nCorrectors 2;
    nNonOrthogonalCorrectors 1;
}
"""))
write("system/decomposeParDict", f"numberOfSubdomains {a.np};\ndecomposer scotch;\n")
A_CH = a.ncol * S1 * DZ
(case / "case_info.txt").write_text(
    f"bundle {a.bundle}\nU0 {a.U0}\nT {a.T}\nrho {RHO:.6g}\nnu {NU:.6g}\nD {D}\nS1 {S1}\nncol {a.ncol}\nntubes {N}\n"
    f"A_channel {A_CH:.6g}\ndeposit_mm {a.deposit}\ndep_shape {a.dep_shape}\ntransient {a.transient}\nmodel {a.model}\n"
    f"mesh {a.nt}x{a.nr}\n")
sigma = 1 - D / S1
umax = a.U0 / sigma
print(f"{a.bundle} U0 {a.U0} T {a.T}: rho {RHO:.4f} nu {NU:.3g}, d {D * 1000:.0f} mm, u_max {umax:.2f}, "
      f"Re {umax * D / NU:.0f}, blocks {len(blocks)}")
