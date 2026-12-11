#!/bin/bash
# orion 09i5: D tensor + E + F every cycle 155-175, from the cycle-120 restarts of t9C (ea0d02abc, 09i4 command) and t9B (e6094f499, 09i1 command); 4 H200 of 9739272 after 09i3's traces
W=/resnick/scratch/jingze/ddump_1210 C=/resnick/scratch/jingze/cand4_1209; H=9650876 N=hpc-sm-02-11; c=32253; st() { echo "$(date '+%F %T') $*" >> $W/status; }
:
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
K0="rad_vet/face_average=depth rad_vet/face_opacity_x1=arithmetic rad_vet/face_pressure_lat=depth rad_vet/advect_face=hydro rad_vet/flux_cone=true rad_vet/lz_return=star hydro/wb_ext_ref=false time/dt_retry=true time/ndiag=1 time/tlim=1e30 output6/dt=0 output7/dt=0"
O="output2/dt=1e30 output5/dt=1e30 output3/variable=vet output3/id=vet output3/dt=0 output3/dcycle=1 output3/bin_double=true output9/variable=vet_vet output9/id=vet_vet output9/dt=0 output9/dcycle=1 output9/bin_double=true job/final_restart=false time/nlim=$((c+175))"
FS="rad_vet/face_surface=true rad_vet/face_donor_both=true"
go() { local n=$1 b=$2 r=$3 dk=$4; shift 4; local D=$W/$n; mkdir -p $D/bin; cd $D; st "$n start $(md5sum < $b | cut -c1-32) rst $r"
 ( while true; do for f in $D/bin/*.bin; do [ -e "$f" ] || continue; k=$(head -c 4096 "$f" | grep -aoE 'cycle= *[0-9]+' | grep -oE '[0-9]+$'); [ -n "$k" ] && [ $((k-c)) -lt 155 ] && rm -f "$f"; done; sleep 20; done ) & local dl=$!
 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 60 -J dd_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $b -r $r -i $dk -d $D "$@" < /dev/null > log 2>&1; local rc=$?; sleep 25; kill $dl
 for f in $D/bin/*.bin; do k=$(head -c 4096 "$f" | grep -aoE 'cycle= *[0-9]+' | grep -oE '[0-9]+$'); [ $((k-c)) -lt 155 ] && rm -f "$f"; done
 (cd $D/bin; md5sum *.bin > ../md5.txt); st "$n done rc=$rc CW $(grep -c 'CLEAN WARNING' log) RETRY $(grep -c '^DT_RETRY' log) dumps $(ls $D/bin | wc -l) $(grep '^elapsed=' log | tail -1)"; }
go t9C_D $C/bin/athena_fv_du_ea0d02abc /resnick/scratch/jingze/nf2_1210/runs/t9C/rst/t9l62.00016.rst /resnick/scratch/jingze/nf2_1210/t9deck.athinput $K0 rad_vet/verbose=1 $FS rad_vet/closure_c1_line=false rad_vet/ray_foot=overlap rad_vet/ray_cut_r=0.003 $O
go t9B_D $C/bin/athena_fv_dp_e6094f499 /resnick/scratch/jingze/nf_1210/runs/t9B/rst/t9l62.00016.rst /resnick/scratch/jingze/nf_1210/t9deck.athinput $K0 rad_vet/verbose=2 $FS $O
st "DDUMP COMPLETE"
