W=/resnick/scratch/jingze/ringstr_1210 C=/resnick/scratch/jingze/cand4_1209; B=$C/bin/athena_fv_db_3f5d26b43; R0=$C/runs/P_m/rst/m35mms.00011.rst; c0=157890
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1; st() { echo "$(date '+%F %T') $*" >> $W/status; }
K="rad_vet/newton_conv_max=1e-7 rad_vet/face_average=depth rad_vet/face_opacity_x1=arithmetic rad_vet/face_pressure_lat=depth rad_vet/advect_face=hydro rad_vet/flux_cone=true hydro/wb_ext_ref=false time/dt_retry=true rad_vet/verbose=1 time/ndiag=1 time/tlim=1e30"
O=""; for n in 2 3 5 6 7 9; do O="$O output$n/dt=1e30"; done
# go NAME HOLDER NODE LZ RST NLIM PROBE KEYS...
go() { local n=$1 H=$2 N=$3 lz=$4 r=$5 nl=$6 pp=$7; shift 7; local D=$W/runs/$n; mkdir -p $D; cd $D; cp $W/m35mms_final.athinput deck.athinput; st "$n start $(md5sum < $B | cut -c1-8) $N $lz rst $(basename $r) nlim $nl"; local E=""; [ $pp = 1 ] && E="PF_PROBE=1"
  OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=${MEM:-440G} --gres=gpu:nvidia_h200:4 --mpi=pmix -t 240 -J rs_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $E $B -r $r -i deck.athinput $O $K rad_vet/lz_return=$lz time/nlim=$nl "$@" -d $D < /dev/null > log 2>&1; local rc=$?
  st "$n done rc=$rc CW $(grep -c 'CLEAN WARNING' log) RETRY $(grep -c '^DT_RETRY' log) $(grep '^elapsed=' log | tail -1)"; }
