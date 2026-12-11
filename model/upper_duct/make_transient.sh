#!/bin/bash
# Turn a converged steady case (reconstructed, latest time written) into a transient one.
# Usage: make_transient.sh <steady_case> <new_case> [model: SAS|URANS|DES] [endTime s] [nProcs]
# Example on the 8-core PC:  ./make_transient.sh hc1 hc1_tr SAS 4 8
#   then: cd hc1_tr && decomposePar && mpirun -np 8 foamRun -parallel > log.foamRun 2>&1 &
# Time-averaged fields (UMean, pMean, UPrime2Mean) start after 1 s (flow-through of the cyclone ~0.5 s).
set -e
SRC=$1; DST=$2; MODEL=${3:-SAS}; TEND=${4:-4}; NP=${5:-8}
[ -d "$SRC" ] || { echo "no $SRC"; exit 1; }
LAST=$(ls -d "$SRC"/[0-9]* | sed 's#.*/##' | sort -g | tail -1)
mkdir -p "$DST"; cp -r "$SRC"/constant "$SRC"/system "$DST"/; rm -rf "$DST"/0; cp -r "$SRC/$LAST" "$DST"/0
rm -f "$DST"/0/phi "$DST"/0/uniform/time 2>/dev/null || true
rm -rf "$DST"/0/uniform "$DST"/processor* 2>/dev/null || true

case $MODEL in
  SAS)   TM='simulationType RAS; RAS { model kOmegaSSTSAS; turbulence on; delta cubeRootVol; }' ;;
  URANS) TM='simulationType RAS; RAS { model kOmegaSST; turbulence on; }' ;;
  DES)   TM='simulationType LES; LES { model kOmegaSSTDES; turbulence on; delta cubeRootVol; }' ;;
  *) echo "model SAS|URANS|DES"; exit 1 ;;
esac
HDR='FoamFile { format ascii; class dictionary; object %s; }\n'
{ printf "$HDR" momentumTransport; echo "$TM"; } > "$DST"/constant/momentumTransport

{ printf "$HDR" controlDict; cat <<EOF
solver incompressibleFluid;
startFrom latestTime; startTime 0; stopAt endTime; endTime $TEND;
deltaT 2e-4; adjustTimeStep yes; maxCo 2; maxDeltaT 2e-3;
writeControl adjustableRunTime; writeInterval 0.25; purgeWrite 0;
writeFormat binary; writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable true;
functions
{
    #includeFunc patchAverage(name=pin, patch=inlet, fields=(p))
    #includeFunc patchAverage(name=pout, patch=outlet, fields=(p U))
    #includeFunc patchFlowRate(patch=outlet)
    #includeFunc Q
    probes
    {
        type probes; libs ("libsampling.so");
        writeControl timeStep; writeInterval 5;
        fields (U p);
        // vortex core along the HC axis, VF mouth, VF pipe, cone wall ring
        probeLocations ( (0 0 46) (0 0 49) (0 0 52) (0 0 55) (-0.1 0.215 57.5) (-0.1 0.215 59.5)
                         (2.3 0 50) (0 2.3 50) (-2.3 0 50) (0 -2.3 50) );
    }
    fieldAverage1
    {
        type fieldAverage; libs ("libfieldFunctionObjects.so");
        timeStart 1; writeControl writeTime;
        fields ( U { mean on; prime2Mean on; base time; } p { mean on; prime2Mean off; base time; } );
    }
    // snapshots for a GIF: cut planes every 0.02 s
    cutsTr
    {
        type surfaces; libs ("libsampling.so");
        writeControl adjustableRunTime; writeInterval 0.02; timeStart 1;
        surfaceFormat raw; interpolationScheme cellPoint; fields (U p);
        surfaces
        {
            yc1 { type cutPlane; point (0 0 50); normal (0 1 0); interpolate true; }
            z50 { type cutPlane; point (0 0 50); normal (0 0 1); interpolate true; }
            z55 { type cutPlane; point (0 0 55); normal (0 0 1); interpolate true; }
        }
    }
}
EOF
} > "$DST"/system/controlDict

FVS="$DST"/system/fvSchemes
sed -i 's/ddtSchemes *{[^}]*}/ddtSchemes { default backward; }/' "$FVS"
if [ "$MODEL" != URANS ]; then
  sed -i 's/div(phi,U) bounded Gauss linearUpwindV grad(U);/div(phi,U) Gauss LUST grad(U);/' "$FVS"
else
  sed -i 's/div(phi,U) bounded Gauss linearUpwindV grad(U);/div(phi,U) Gauss linearUpwindV grad(U);/' "$FVS"
fi
sed -i 's/div(phi,k) bounded Gauss upwind;/div(phi,k) Gauss limitedLinear 1;/; s/div(phi,omega) bounded Gauss upwind;/div(phi,omega) Gauss limitedLinear 1;/' "$FVS"

{ printf "$HDR" fvSolution; cat <<'EOF'
solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-6; relTol 0.02; }
    pFinal { $p; relTol 0; }
    "(U|k|omega)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-7; relTol 0.05; }
    "(U|k|omega)Final" { $U; relTol 0; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 1; }
relaxationFactors { equations { ".*" 1; } }
cache { grad(U); }
EOF
} > "$DST"/system/fvSolution

sed -i "s/numberOfSubdomains *[0-9]*;/numberOfSubdomains $NP;/" "$DST"/system/decomposeParDict
echo "$DST ready: model $MODEL, endTime $TEND s, $NP procs, start from $SRC/$LAST"
