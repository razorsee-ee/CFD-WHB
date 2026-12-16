#!/bin/bash
# Resume a calib_pass.sh case after a container restart: continue from the latest saved time to endTime.
#   bash tools/calib_resume.sh <name>
export PATH=/opt/venv/bin:$PATH; source /opt/of14env.sh
export OMPI_MCA_hwloc_base_binding_policy=none PRTE_MCA_hwloc_default_binding_policy=none
. "$WM_PROJECT_DIR/bin/tools/RunFunctions"
N=$1; REPO=$(cd "$(dirname "$0")/.." && pwd); cd /root/run/$N || exit 1
sed -i -E 's/^startFrom\s+\w+;/startFrom       latestTime;/' system/controlDict
k=1; while [ -f log.foamRun.part$k ]; do k=$((k+1)); done; mv log.foamRun log.foamRun.part$k
runParallel foamRun && runApplication reconstructPar -latestTime
cd /root/run && python3 $REPO/model/whb_summary.py $N > $N/summary.txt 2>&1
echo DONE
