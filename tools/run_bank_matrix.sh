#!/bin/bash
# Night matrix of resolved tube-bank cases (model/make_bank_of14.py), resumable (a case with "End" in its
# log is skipped). Steady runs first, then transient runs started from the matching steady solution.
#   bash tools/run_bank_matrix.sh [cores]       results: $FOAM_RUN/bank/, table: $FOAM_RUN/bank/summary.txt
# Env: WAIT_V0=1 - first wait for the bypdirty v0 variant, then stop the bypdirty series (resume later with
# the same series command: finished variants are skipped).
NP=${1:-8}
REPO=$(cd "$(dirname "$0")/.." && pwd)
PY=~/venvs/cfd/bin/python
OUT=$FOAM_RUN/bank
mkdir -p "$OUT"
cd "$OUT" || exit 1

if [ "${WAIT_V0:-0}" = 1 ]; then
    until [ -f "$FOAM_RUN/bypdirty_v0_base_2/summary.json" ]; do sleep 60; done
    sleep 90                                  # let the series write its table/report
    tmux kill-session -t bypdirty 2>/dev/null
    sleep 5; pkill -x foamRun; sleep 5
    echo "$(date '+%d.%m %H:%M') bypdirty stopped after v0" >> "$OUT/progress.txt"
fi

run_case() {   # name, steady-source-or-empty, generator args...
    local name=$1 src=$2; shift 2
    local c=$OUT/$name
    if [ -f "$c/log.foamRun" ] && grep -q "^End" "$c/log.foamRun"; then return; fi
    echo "$(date '+%d.%m %H:%M') start $name: $*" >> "$OUT/progress.txt"
    "$PY" "$REPO/model/make_bank_of14.py" "$c" --np "$NP" "$@" > "$c.gen.txt" 2>&1 || { cat "$c.gen.txt" >> "$OUT/progress.txt"; return; }
    (
        cd "$c" || exit 1
        blockMesh > log.blockMesh 2>&1
        if [ -n "$src" ]; then
            last=$(ls -1 "$OUT/$src" | grep -E '^[0-9.]+$' | sort -g | tail -1)
            for f in U p k omega nut; do [ -f "$OUT/$src/$last/$f" ] && cp "$OUT/$src/$last/$f" 0/; done
        fi
        decomposePar > log.decomposePar 2>&1
        mpirun -np "$NP" foamRun -parallel > log.foamRun 2>&1
        reconstructPar -latestTime > log.reconstructPar 2>&1
        rm -rf processor*
    )
    echo "$(date '+%d.%m %H:%M') done  $name: $(tail -3 "$c/log.foamRun" | grep -c End) $(grep -c '^Time = ' "$c/log.foamRun") steps" >> "$OUT/progress.txt"
    "$PY" "$REPO/model/bank_result.py" "$OUT"/*/ > "$OUT/summary.txt" 2>&1
}

export OMPI_MCA_hwloc_base_binding_policy=none PRTE_MCA_hwloc_default_binding_policy=none
# --- steady (SST, y+ < 1, 4 cyclic lanes): mesh study at 5 m/s, then velocities, evaporator, deposits
run_case sh_u5_m16   "" --U0 5 --nt 16 --nr 28 --iters 3000
run_case sh_u5_m24   "" --U0 5 --iters 3000
run_case sh_u5_m32   "" --U0 5 --nt 32 --nr 52 --iters 3000
for u in 3 7 10; do run_case sh_u${u}_m24 "" --U0 $u --iters 3000; done
for u in 3 5 7 10; do run_case ev_u${u}_m24 "" --bundle EVAP --U0 $u --iters 3000; done
for d in 4 8; do run_case sh_u5_dep${d} "" --U0 5 --deposit $d --iters 3000; done
run_case ev_jin_st   "" --bundle EVAP --U0 5 --nu 2.015e-5 --iters 3000      # Re_max 15200 as Jin/Shim (s1/d 2.67, s2/d 2.31)
# --- transient (PIMPLE, 2 s: ~1 s spin-up, average over the last half), most important first
run_case sh_u5_tr    sh_u5_m24 --U0 5 --transient 2
run_case sh_u5_lm    sh_u5_m24 --U0 5 --transient 2 --model SSTLM
run_case ev_jin_tr   ev_jin_st --bundle EVAP --U0 5 --nu 2.015e-5 --transient 2
run_case sh_u7_tr    sh_u7_m24 --U0 7 --transient 2
run_case sh_u3_tr    sh_u3_m24 --U0 3 --transient 2
run_case sh_u5_lam   sh_u5_m24 --U0 5 --transient 2 --model laminar
run_case ev_u5_tr    ev_u5_m24 --bundle EVAP --U0 5 --transient 2
run_case sh_u5_dep8w_tr sh_u5_dep8 --U0 5 --deposit 8 --dep_shape wedge --transient 2   # realistic: windward ridge, clean flanks
run_case sh_u10_tr   sh_u10_m24 --U0 10 --transient 2
echo "$(date '+%d.%m %H:%M') matrix done" >> "$OUT/progress.txt"
