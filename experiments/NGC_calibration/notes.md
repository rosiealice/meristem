##Subset data with tool 

rm /cluster/work/users/rosief/subset_crujra/.point_cache/*

cd /cluster/work/users/rosief/git/nextgencarbon_ppe_tuning

python subset_crujra_sites.py sites.csv --outdir /cluster/work/users/rosief/subset_crujra  --datm-syr 1920 --datm-eyr 2000 --jobs 8 --no-mpi-serial --create-surface

cd /cluster/work/users/rosief/noresm3_0_beta31a/cime/scripts

 ./create_newcase --case singlepoints/Hyytiala_sgp_fates\
  --compset 2000_DATM%CRUJRA2024b_CLM60%FATES_SICE_SOCN_SROF_SGLC_SWAV \
  --res CLM_USRDAT --machine betzy --project nn2345k \
  --user-mods-dirs /cluster/work/users/rosief/subset_crujra/Hyytiala/user_mods \
  --run-unsupported


cd /cluster/work/users/rosief/noresm3_0_beta31a/cime/scripts/singlepoints
cd Hyytiala_sgp_fates


./xmlchange STOP_N=5
./xmlchange RESUBMIT=10
./xmlchange STOP_OPTION=nyears
./xmlchange JOB_WALLCLOCK_TIME=02:20:00

# add to user_nl_clm
fsurdat = '$CLM_USRDAT_DIR/surfdata_Hyytiala_hist_2000_78pfts_c261203.nc'
hist_fincl1 = 'FATES_VEGC_SZPF', 'FATES_VEGC_APPF'

./case.setup
./case.build
./case.submit 
