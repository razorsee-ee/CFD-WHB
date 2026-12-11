#!/bin/bash
# Coarse cold-flow case of the upper system (furnace top -> 2 cyclones -> merge -> inclined duct), OpenFOAM-14,
# incompressibleFluid, k-omega SST, steady SIMPLE. Gas: 89.16 kg/s at 756 C, rho 0.366 -> 244 m3/s (bypass thread 11.12).
# Usage: make_case_upper.sh CASE_DIR PATCH_DIR(with inlet/outlet/walls.stl) [CELL=0.3]
set -e
C=$1; P=$2; D=${3:-0.3}
mkdir -p $C/system $C/constant/geometry $C/0
cp $P/inlet.stl $P/outlet.stl $P/walls.stl $C/constant/geometry/
FINE=${FINE:-0}   # 1: whole cyclones + outlet pipes at 0.075 m, vortex finders at 0.0375 m (needs $P/vortex_finders.stl)
[ "$FINE" = 1 ] && cp $P/vortex_finders.stl $C/constant/geometry/
JETQ=${JETQ:-2.46}   # m3/s at the model density: momentum-matched to ~0.25 kg/s of 8 barg air through a 12 mm tube
[ -f $P/jet.stl ] && cp $P/jet.stl $C/constant/geometry/
hdr() { printf 'FoamFile\n{\n    format ascii;\n    class %s;\n    object %s;\n}\n' $1 $2; }
python3 - "$D" > $C/system/blockMeshDict <<'PY'
import sys, math
d = float(sys.argv[1]); lo = (-20.6, -3.1, 41.3); hi = (13.1, 9.6, 63.0)
n = [max(1, round((h - l) / d)) for l, h in zip(lo, hi)]
print("FoamFile { format ascii; class dictionary; object blockMeshDict; }")
print("vertices ( (%g %g %g) (%g %g %g) (%g %g %g) (%g %g %g) (%g %g %g) (%g %g %g) (%g %g %g) (%g %g %g) );" % (
    lo[0], lo[1], lo[2], hi[0], lo[1], lo[2], hi[0], hi[1], lo[2], lo[0], hi[1], lo[2],
    lo[0], lo[1], hi[2], hi[0], lo[1], hi[2], hi[0], hi[1], hi[2], lo[0], hi[1], hi[2]))
print("blocks ( hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1) );" % tuple(n))
print("boundary ( bg { type patch; faces ( (0 3 2 1) (4 5 6 7) (0 1 5 4) (2 3 7 6) (0 4 7 3) (1 2 6 5) ); } );")
PY
{ hdr dictionary surfaceFeaturesDict; cat <<'X'
surfaces ("walls.stl");
includedAngle 150;
subsetFeatures { nonManifoldEdges no; openEdges yes; }
X
} > $C/system/surfaceFeaturesDict
{ hdr dictionary snappyHexMeshDict; cat <<'X'
castellatedMesh true; snap true; addLayers false;
geometry
{
    inlet  { type triSurface; file "inlet.stl"; }
    outlet { type triSurface; file "outlet.stl"; }
    walls  { type triSurface; file "walls.stl"; }
    vfz1   { type cylinder; point1 (-0.10 0.215 53.2); point2 (-0.10 0.215 56.3); radius 1.6; }
    vfz2   { type cylinder; point1 (-0.10 6.294 53.2); point2 (-0.10 6.294 56.3); radius 1.6; }
};
castellatedMeshControls
{
    maxLocalCells 2000000; maxGlobalCells 6000000; minRefinementCells 10; maxLoadUnbalance 0.1;
    nCellsBetweenLevels 2;
    features ( { file "walls.eMesh"; level 1; } );
    refinementSurfaces
    {
        inlet  { level (0 0); patchInfo { type patch; } }
        outlet { level (0 0); patchInfo { type patch; } }
        walls  { level (1 1); patchInfo { type wall; } }
    }
    resolveFeatureAngle 30;
    refinementRegions   // vortex finders: thin wall -> 0.075 m cells around it
    {
        vfz1 { mode inside; level 2; }
        vfz2 { mode inside; level 2; }
    }
    insidePoint (9.1501 3.2501 50.001);
    allowFreeStandingZoneFaces true;
}
snapControls { nSmoothPatch 3; tolerance 2.0; nSolveIter 50; nRelaxIter 5; nFeatureSnapIter 10;
               implicitFeatureSnap false; explicitFeatureSnap true; multiRegionFeatureSnap false; }
addLayersControls { relativeSizes true; layers {} expansionRatio 1.2; finalLayerThickness 0.5; minThickness 0.1; }
meshQualityControls { #includeEtc "caseDicts/mesh/generation/meshQualityDict" }
mergeTolerance 1e-6;
X
} > $C/system/snappyHexMeshDict
if [ "$FINE" = 1 ]; then python3 - $C/system/snappyHexMeshDict <<'PY'
import sys
f = sys.argv[1]; s = open(f).read()
geo = """    vf     { type triSurface; file "vortex_finders.stl"; }
    cz1    { type cylinder; point1 (0 0 41.7); point2 (0 0 56.2); radius 2.6; }
    cz2    { type cylinder; point1 (0 6.509 41.7); point2 (0 6.509 56.2); radius 2.6; }
    op1    { type cylinder; point1 (-0.10 0.215 56.0); point2 (-0.10 0.215 62.6); radius 1.2; }
    op2    { type cylinder; point1 (-0.10 6.294 56.0); point2 (-0.10 6.294 62.6); radius 1.2; }
"""
s = s.replace('    vfz1   {', geo + '    vfz1   {', 1)
s = s.replace("        vfz1 { mode inside; level 2; }\n        vfz2 { mode inside; level 2; }",
              "        cz1 { mode inside; level 2; }\n        cz2 { mode inside; level 2; }\n"
              "        op1 { mode inside; level 2; }\n        op2 { mode inside; level 2; }\n"
              "        vf  { mode distance; levels ((0.12 3)); }")
s = s.replace("maxLocalCells 2000000;", "maxLocalCells 4000000;")
open(f, "w").write(s)
PY
fi
{ hdr dictionary controlDict; cat <<'X'
solver incompressibleFluid;
startFrom latestTime; startTime 0; stopAt endTime; endTime 3000; deltaT 1;
writeControl timeStep; writeInterval 500; purgeWrite 2; writeFormat binary; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable true;
functions
{
    #includeFunc patchAverage(name=pin, patch=inlet, fields=(p))
    #includeFunc patchAverage(name=pout, patch=outlet, fields=(p U))
    #includeFunc patchFlowRate(patch=outlet)
    #includeFunc residuals(p, U, k, omega)
}
X
} > $C/system/controlDict
{ hdr dictionary decomposeParDict; echo "numberOfSubdomains 4; method scotch;"; } > $C/system/decomposeParDict
{ hdr dictionary fvSchemes; cat <<'X'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; grad(k) cellLimited Gauss linear 1; grad(omega) cellLimited Gauss linear 1; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwindV grad(U);
    div(phi,k) bounded Gauss upwind;
    div(phi,omega) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear limited 0.5; }
interpolationSchemes { default linear; }
snGradSchemes { default limited 0.5; }
wallDist { method meshWave; }
X
} > $C/system/fvSchemes
{ hdr dictionary fvSolution; cat <<'X'
solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.05; }
    Phi { $p; }
    "(U|k|omega)" { solver smoothSolver; smoother GaussSeidel; tolerance 1e-8; relTol 0.1; nSweeps 1; }
}
SIMPLE { nNonOrthogonalCorrectors 1; consistent yes; residualControl { p 1e-4; U 1e-5; } }
potentialFlow { nNonOrthogonalCorrectors 10; }
relaxationFactors { equations { U 0.7; k 0.5; omega 0.5; } fields { p 0.3; } }
cache { grad(U); }
X
} > $C/system/fvSolution
{ hdr dictionary physicalProperties; echo "viscosityModel constant; nu 1.06e-4;   // mu 3.89e-5 / rho 0.366"; } > $C/constant/physicalProperties
{ hdr dictionary momentumTransport; echo "simulationType RAS; RAS { model kOmegaSST; turbulence on; }"; } > $C/constant/momentumTransport
{ hdr volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);
boundaryField
{
    inlet  { type flowRateInletVelocity; volumetricFlowRate 243.6; }   // 89.16 kg/s / 0.366
    outlet { type pressureInletOutletVelocity; value uniform (0 0 0); }
    walls  { type noSlip; }
}
X
} > $C/0/U
{ hdr volScalarField p; cat <<'X'
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;
boundaryField
{
    inlet  { type zeroGradient; }
    outlet { type totalPressure; p0 uniform 0; }
    walls  { type zeroGradient; }
}
X
} > $C/0/p
{ hdr volScalarField k; cat <<'X'
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0.2;
boundaryField
{
    inlet  { type turbulentIntensityKineticEnergyInlet; intensity 0.05; value uniform 0.2; }
    outlet { type inletOutlet; inletValue uniform 0.2; value uniform 0.2; }
    walls  { type kqRWallFunction; value uniform 0.2; }
}
X
} > $C/0/k
{ hdr volScalarField omega; cat <<'X'
dimensions [0 0 -1 0 0 0 0]; internalField uniform 3;
boundaryField
{
    inlet  { type turbulentMixingLengthFrequencyInlet; mixingLength 0.5; value uniform 3; }
    outlet { type inletOutlet; inletValue uniform 3; value uniform 3; }
    walls  { type omegaWallFunction; value uniform 3; }
}
X
} > $C/0/omega
{ hdr volScalarField nut; cat <<'X'
dimensions [0 2 -1 0 0 0 0]; internalField uniform 0;
boundaryField
{
    inlet  { type calculated; value uniform 0; }
    outlet { type calculated; value uniform 0; }
    walls  { type nutkWallFunction; value uniform 0; }
}
X
} > $C/0/nut
cp "$(dirname "$0")/make_case_cuts.dict" $C/system/cuts   # foamPostProcess -solver incompressibleFluid -dict system/cuts -latestTime
# solids-loading swirl damping (Muschelknautz, user 11.12: 600 t/h per cyclone): tangential Forchheimer drag in a
# wall layer (DELTA) of both cyclone bodies (cylinder + cone + roof). FTH = Forchheimer f in the theta direction, 1/m.
FTH=${FTH:-0}; DELTA=${DELTA:-0.3}
if [ "$FTH" != "0" ]; then
for k in 1 2; do
  if [ $k = 1 ]; then CY=0.0; else CY=6.509; fi
  python3 - $CY $DELTA >> $C/system/createZonesDict.tmp <<'PY'
import sys
cy, d = float(sys.argv[1]), float(sys.argv[2]); k = 1 if cy == 0 else 2
z0, z1, zr, R, Rb, Ro = 42.081, 49.545, 56.079, 2.5, 0.5, 2.52
P = lambda z: f"(0 {cy} {z})"
print(f"""damp{k}
{{
    type union; zoneType cell;
    cyl{k}  {{ type annulus; zoneType cell; point1 {P(z1)}; point2 {P(zr + 0.01)}; outerRadius {Ro}; innerRadius {R - d}; }}
    roof{k} {{ type annulus; zoneType cell; point1 {P(zr - d)}; point2 {P(zr + 0.01)}; outerRadius {Ro}; innerRadius 1.30; }}
    cone{k}
    {{
        type difference;
        coneO{k} {{ type truncatedCone; zoneType cell; point1 {P(z0)}; radius1 {Rb + 0.02}; point2 {P(z1)}; radius2 {Ro}; }}
        coneI{k} {{ type truncatedCone; zoneType cell; point1 {P(z0 - 0.01)}; radius1 {max(Rb - d, 0.05)}; point2 {P(z1 + 0.01)}; radius2 {R - d}; }}
    }}
}}""")
PY
done
{ hdr dictionary createZonesDict; cat $C/system/createZonesDict.tmp; } > $C/system/createZonesDict; rm $C/system/createZonesDict.tmp
{ hdr dictionary fvModels; for k in 1 2; do
  if [ $k = 1 ]; then CY=0.0; else CY=6.509; fi
  cat <<Z
damp$k
{
    type porosityForce;
    porosityForce
    {
        cellZone damp$k;
        type DarcyForchheimer;
        d (0 0 0);
        f (0 $FTH 0);                 // local (r, theta, z)
        coordinateSystem
        {
            type cartesian;
            origin (0 $CY 0);
            coordinateRotation { type cylindrical; axis (0 0 1); }
        }
    }
}
Z
done; } > $C/constant/fvModels
fi
if [ -f $P/jet.stl ]; then python3 - $C $JETQ <<'PY'
import sys, re
C, q = sys.argv[1], sys.argv[2]
f = C + "/system/snappyHexMeshDict"; s = open(f).read()
s = s.replace('    walls  { type triSurface; file "walls.stl"; }', '    walls  { type triSurface; file "walls.stl"; }\n    jet    { type triSurface; file "jet.stl"; }', 1)
s = s.replace('        walls  { level (1 1); patchInfo { type wall; } }', '        walls  { level (1 1); patchInfo { type wall; } }\n        jet    { level (3 3); patchInfo { type patch; } }', 1)
s = s.replace('    refinementRegions   // vortex finders: thin wall -> 0.075 m cells around it\n    {', '    refinementRegions   // vortex finders: thin wall -> 0.075 m cells around it\n    {\n        jet { mode distance; levels ((0.5 3) (1.2 2)); }', 1)
open(f, "w").write(s)
bc = {"U": f"jet {{ type flowRateInletVelocity; volumetricFlowRate {q}; }}",
      "p": "jet { type zeroGradient; }",
      "k": "jet { type turbulentIntensityKineticEnergyInlet; intensity 0.1; value uniform 1; }",
      "omega": "jet { type turbulentMixingLengthFrequencyInlet; mixingLength 0.01; value uniform 100; }",
      "nut": "jet { type calculated; value uniform 0; }"}
for k, v in bc.items():
    g = C + "/0/" + k; t = open(g).read(); t = t.replace("boundaryField\n{", "boundaryField\n{\n    " + v, 1); open(g, "w").write(t)
PY
fi
echo "case $C ready (cell $D m)"
