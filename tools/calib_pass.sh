# one calibration pass: calib.sh <name> <prev_case> <TA> <Rd> <Rw> <R_each> [iters]
export PATH=/opt/venv/bin:$PATH; source /opt/of14env.sh
export OMPI_MCA_hwloc_base_binding_policy=none PRTE_MCA_hwloc_default_binding_policy=none
. "$WM_PROJECT_DIR/bin/tools/RunFunctions"
N=$1; PREV=$2; TA=$3; RD=$4; RW=$5; RE=$6; IT=${7:-1500}; REPO=/home/user/CFD-WHB; cd /root/run
python3 $REPO/model/make_case_of14.py $N --res 0.15 --ny 16 --np 4 --iters $IT --ta $TA \
 --lts --lts_co 2 --t_in 753 --steam_kg_s 13.96 --spray_kg_s 0.443 --spray_split 0.113,0.452,0.435 \
 --extra_air_nm3_h 8612 --extra_n2_nm3_h 2000 --extra_water_t_h -6.87 --dust_frac 0.7 \
 --duct_R $RD --wall_R $RW --bundle_R_each $RE --bundle_dp_fac 1.0 --inlet_profile /root/run/whb_inlet_profile.csv \
 --dcs_gas 711.6,684.5,661.4,634.1,622 --dcs_q 2.03,2.12,2.11,1.27 > $N.make.txt 2>&1 || exit 1
sed -i -E 's/^writeInterval\s+[0-9]+;/writeInterval   500;/' $N/system/controlDict
( cd $N && runApplication blockMesh && { [ -f system/refineMeshDict ] && runApplication refineMesh; true; } && runApplication createZones \
  && runApplication mapFields ../$PREV -consistent -sourceTime latestTime && runApplication decomposePar && runParallel foamRun && runApplication reconstructPar -latestTime )
python3 $REPO/model/whb_summary.py $N > $N/summary.txt 2>&1
echo DONE
