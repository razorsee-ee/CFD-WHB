#!/bin/bash
# "Ideal" clean boiler, steady part: coupled passes like model/run_coupled.sh, plus the drum steam flow updated
# after each pass from the extra evaporative heat of the clean boiler (walls + ducts + evaporator):
#   steam = STEAM0 + (Q_gas - Q_SH - Q_EVAP0) / dh_evap      (no relaxation: Q_gas hardly depends on it)
# K0=<k> resumes from pass k (pass k-1 must be finished).
# STEAM0 / Q_EVAP0: reference fouled run (k1d, profile inlet: 13.96 kg/s, Q_gas - Q_SH = 15.69 - 7.80 MW).
# dh_evap: latent heat at 41.7 bar abs (drum water saturated, feed-water subcooling ignored).
#
#   bash tools/run_ideal.sh <dir> <cores> <cell_m> <passes> [make_case_of14.py args ...]
BASE=$1; NP=$2; RES=$3; NOUT=$4; shift 4
EXTRA="$*"
REPO=$(cd "$(dirname "$0")/.." && pwd)
PY=${PY:-$(command -v python3)}
export PYTHONUTF8=1 PYTHONIOENCODING=utf-8
export OMPI_MCA_hwloc_base_binding_policy=none PRTE_MCA_hwloc_default_binding_policy=none
. "$WM_PROJECT_DIR/bin/tools/RunFunctions"
NY=$("$PY" -c "print(max(6, round(4.65 / (2 * $RES))))")
STEAM0=${STEAM0:-13.96}; QEV0=${QEV0:-7.89}; DH=${DH:-1.712}
STEAM=${STEAM:-$STEAM0}
TA="${TA:-}"
K0=${K0:-1}
PREV=$([ "$K0" -gt 1 ] && echo "${BASE}_$((K0 - 1))")
for k in $(seq "$K0" "$NOUT"); do
    DIR="${BASE}_$k"
    ITERS=$([ "$k" = 1 ] && echo "${ITERS1:-3000}" || echo "${ITERSN:-1500}")
    echo "$(date +%H:%M) pass $k/$NOUT: $DIR steam $STEAM ${TA:+(steam T: $TA)}"
    "$PY" "$REPO/model/make_case_of14.py" "$DIR" --res "$RES" --ny "$NY" --np "$NP" --iters "$ITERS" \
        --steam_kg_s "$STEAM" ${TA:+--ta $TA} $EXTRA > "$DIR.make.txt" 2>&1 || { cat "$DIR.make.txt"; exit 1; }
    # intermediate writes every 500 iterations (restart after a container stop: startFrom latestTime)
    sed -i -E 's/^writeInterval\s+[0-9]+;/writeInterval   500;/' "$DIR/system/controlDict"
    (
        cd "$DIR" || exit 1
        runApplication blockMesh
        [ -f system/refineMeshDict ] && runApplication refineMesh
        [ -f system/subsetMeshDict ] && runApplication subsetMesh -noFields
        if [ -f system/createZonesDict ]; then runApplication createZones; else runApplication topoSet; fi
        [ -n "$PREV" ] && runApplication mapFields "$PREV" -consistent -sourceTime latestTime
        runApplication decomposePar
        runParallel foamRun
        runApplication reconstructPar -latestTime
    )
    "$PY" "$REPO/model/whb_summary.py" "$DIR" > "$DIR/summary.txt" 2>&1
    grep -E "Gas at outlet|Superheaters|Steam \(model|Spray control|Pressure drop" "$DIR/summary.txt"
    "$PY" "$REPO/model/monitor.py" "$DIR" > /dev/null 2>&1
    NEXT=$(cat "$DIR/ta_next.txt" 2>/dev/null)
    OLD=${TA:-413,361,312,270}
    [ -n "$NEXT" ] && TA=$("$PY" -c "o=[float(x) for x in '$OLD'.split(',')]; n=[float(x) for x in '$NEXT'.split(',')]; print(','.join(f'{(a+b)/2:.1f}' for a,b in zip(o,n)))")
    STEAM=$("$PY" -c "
import json; d = json.load(open('$DIR/summary.json'))
new = $STEAM0 + (d['Q_gas_MW'] - d['Q_sh_MW'] - $QEV0) / $DH
print(f'{new:.3f}')")
    PREV="$DIR"
done
