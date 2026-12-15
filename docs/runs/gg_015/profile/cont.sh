export PATH=/opt/venv/bin:$PATH; source /opt/of14env.sh
export OMPI_MCA_hwloc_base_binding_policy=none PRTE_MCA_hwloc_default_binding_policy=none
. "$WM_PROJECT_DIR/bin/tools/RunFunctions"
cd /root/run/ggp_3 && runApplication decomposePar -time 1500 && runParallel foamRun && runApplication reconstructPar -latestTime
python3 /home/user/CFD-WHB/model/whb_summary.py /root/run/ggp_3 > /root/run/ggp_3/summary.txt 2>&1; echo DONE
