# resume pass 1 from latestTime, then pass 2 like run_coupled.sh
export PATH=/opt/venv/bin:$PATH; source /opt/of14env.sh
export OMPI_MCA_hwloc_base_binding_policy=none PRTE_MCA_hwloc_default_binding_policy=none
. "$WM_PROJECT_DIR/bin/tools/RunFunctions"
N=$1; NP=$2; FAC=$3; REPO=/home/user/CFD-WHB; cd /root/run
D1=${N}_1; D2=${N}_2
( cd $D1 && sed -i -E 's/^startFrom\s+\w+;/startFrom       latestTime;/' system/controlDict && mv log.foamRun log.foamRun.part1 && runParallel foamRun && runApplication reconstructPar -latestTime )
python3 $REPO/model/whb_summary.py $D1 > $D1/summary.txt 2>&1
python3 $REPO/model/monitor.py $D1 > /dev/null 2>&1
OLD=404.5,362.5,320.6,273.8; NEXT=$(cat $D1/ta_next.txt)
TA=$(python3 -c "o=[float(x) for x in '$OLD'.split(',')]; n=[float(x) for x in '$NEXT'.split(',')]; print(','.join(f'{(a+b)/2:.1f}' for a,b in zip(o,n)))")
echo "pass 2 TA $TA"
python3 $REPO/model/make_case_of14.py $D2 --res 0.15 --ny 16 --np $NP --iters 1500 --ta $TA \
 --lts --lts_co 5 --t_in 753 --steam_kg_s 13.96 --spray_kg_s 0.443 --spray_split 0.113,0.452,0.435 \
 --extra_water_t_h 4.1 --dust_frac 0.7 --duct_R 0.065 --wall_R 0.082 --bundle_R 0.06 --bundle_dp_fac $FAC \
 --inlet_profile /root/run/whb_inlet_profile.csv --dcs_gas 711.6,684.5,661.4,634.1,622 --dcs_q 2.03,2.12,2.11,1.27 > $D2.make.txt 2>&1 || exit 1
sed -i -E 's/^writeInterval\s+[0-9]+;/writeInterval   500;/' $D2/system/controlDict
( cd $D2 && runApplication blockMesh && { [ -f system/refineMeshDict ] && runApplication refineMesh; true; } && runApplication createZones \
  && runApplication mapFields ../$D1 -consistent -sourceTime latestTime && runApplication decomposePar && runParallel foamRun && runApplication reconstructPar -latestTime )
python3 $REPO/model/whb_summary.py $D2 > $D2/summary.txt 2>&1
echo DONE
