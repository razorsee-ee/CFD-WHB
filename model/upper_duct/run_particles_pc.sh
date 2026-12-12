#!/bin/bash
# After the transient run: export the gas fields from t >= 1 s to VTK, track particles through the changing flow
# (snapshots every 0.1 s, looped), then dust maps and GIFs with the up/down counter panel.
# Usage (from the folder with hc1_tr):  ./tools/run_particles_pc.sh hc1_tr
set -e
C=${1:-hc1_tr}; T=$(dirname "$(readlink -f "$0")"); PY=${PY:-$HOME/venvs/cfd/bin/python}
OUT=$(readlink -f "$C")/particles
cd "$C"
[ -d VTK ] || foamToVTK -fields '(U k omega)' -noFaceZones -time '1:1000' > log.foamToVTK 2>&1
WALLS=$(ls VTK/walls/*.vtk | head -1)
WINDOW=$T/window.npz SNAP_DT=0.1 FRAMES=0.1 REC=30 $PY -I $T/track_particles.py VTK "$OUT" 600 15 | tee log.particles
$PY -I $T/gif_particles.py "$OUT" "$WALLS" "$OUT/gif"
$PY -I $T/plot_dust.py "$OUT" "$OUT/dust" "$WALLS"
echo "done: $OUT (grade.csv, gif/, dust/)"
