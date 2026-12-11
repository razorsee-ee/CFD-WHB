#!/bin/bash
# Coarse cold-flow case of the upper system (furnace top -> 2 cyclones -> merge -> inclined duct), OpenFOAM-14,
# incompressibleFluid, k-omega SST, steady SIMPLE. Gas: 89.16 kg/s at 756 C, rho 0.366 -> 244 m3/s (bypass thread 11.12).
# Usage: make_case_upper.sh CASE_DIR PATCH_DIR(with inlet/outlet/walls.stl) [CELL=0.3]
set -e
C=$1; P=$2; D=${3:-0.3}
mkdir -p $C/system $C/constant/geometry $C/0
cp $P/inlet.stl $P/outlet.stl $P/walls.stl $C/constant/geometry/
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
echo "case $C ready (cell $D m)"
