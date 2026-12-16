#!/bin/bash
# One calibration pass on the DCS 09.12 "stable" period (Ed 15.12): starts from <prev_case> (mapFields), 0.15 m, 4 cores.
# NB: mapFields overwrites fixedValue patches with the source values -> the inlet T is reset from case_info after it
# (bug until 16.12 09:00: c1..c5, b1, b2 kept 753 °C from sgg_3).
#   bash tools/calib_pass.sh <name> <prev_case> <TA> <Rd> <Rw> <R_each: EVAP,IIIb,IIIa,II,I> [iters]
#   front/rear boiler walls: WR_FRONT=<R for x < X_FRONT (default 10.26)>, rear = <Rw>
#   model B: DPF=<fac EVAP,IIIb,IIIa,II,I> bash tools/calib_pass.sh ...
export PATH=/opt/venv/bin:$PATH; source /opt/of14env.sh
export OMPI_MCA_hwloc_base_binding_policy=none PRTE_MCA_hwloc_default_binding_policy=none
. "$WM_PROJECT_DIR/bin/tools/RunFunctions"
N=$1; PREV=$2; TA=$3; RD=$4; RW=$5; RE=$6; IT=${7:-1500}; REPO=$(cd "$(dirname "$0")/.." && pwd); cd /root/run
python3 $REPO/model/make_case_of14.py $N --res 0.15 --ny 16 --np 4 --iters $IT --ta $TA \
 --lts --lts_co 2 --t_in ${TIN:-740} --steam_kg_s 13.32 --spray_kg_s 0.53 --spray_split 0.094,0.434,0.472 --spray_h 443 \
 --gas_kmol 7350.2,1492.1,1282.0,313.1 --dust_frac 0.7 \
 --duct_R $RD --wall_R $RW --bundle_R_each $RE --bundle_dp_fac 1.0 ${DPF:+--dp_fac_each $DPF} --inlet_profile /root/run/whb_inlet_profile.csv \
 --dcs_gas 700.6,673.8,650.6,623.7,612.6 --dcs_q 2.03,2.19,2.08,1.43 --dcs_shaft 718.1 > $N.make.txt 2>&1 || exit 1
sed -i -E 's/^writeInterval\s+[0-9]+;/writeInterval   500;/' $N/system/controlDict
( cd $N && runApplication blockMesh && { [ -f system/refineMeshDict ] && runApplication refineMesh; true; } && runApplication createZones \
  && runApplication mapFields ../$PREV -consistent -sourceTime latestTime && foamDictionary 0/T -entry boundaryField/inlet/value -set "uniform $(awk '/^T_IN/{print $2}' case_info.txt)" && { [ -z "$WR_FRONT" ] || { foamPostProcess -func writeCellCentres -time 0 > log.writeCellCentres 2>&1 && python3 $REPO/tools/split_wall_R.py . ${X_FRONT:-10.26} $WR_FRONT $RW; }; } && runApplication decomposePar && runParallel foamRun && runApplication reconstructPar -latestTime )
python3 $REPO/model/whb_summary.py $N > $N/summary.txt 2>&1
echo DONE
