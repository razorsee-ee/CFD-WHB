source /opt/of14env.sh
cd /root/run
TA=404.5,362.5,320.6,273.8 GEN=make_case_of14.py bash ./model/run_coupled.sh gg 4 0.15 2 \
 --lts --lts_co 5 --t_in 753 --steam_kg_s 13.96 --spray_kg_s 0.443 --spray_split 0.113,0.452,0.435 \
 --extra_water_t_h 4.1 --dust_frac 0.7 --duct_R 0.065 --wall_R 0.082 --bundle_R 0.06 --bundle_dp_fac 1.0 \
 --dcs_gas 711.6,684.5,661.4,634.1,622 --dcs_q 2.03,2.12,2.11,1.27
