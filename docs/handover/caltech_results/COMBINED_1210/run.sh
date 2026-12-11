#!/bin/bash
# orion 09i1: binary B = e6094f499 (dp). t9B (120 + to 300, as fsd1), bsg try t0 t1, b0 b1 (300), z0 z1 (60), then the 2-cycle control abb06512f (dq) if built
W=/resnick/scratch/jingze/nf2_1210 C=/resnick/scratch/jingze/cand4_1209; B=$C/bin/athena_fv_du_ea0d02abc Q=$C/bin/athena_fv_dq_abb06512f H=9650876 N=hpc-sm-02-11
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1; st() { echo "$(date '+%F %T') $*" >> $W/status; }
until [ -s $C/bld_du.out ]; do sleep 5; done; grep -q 'GATE PASS' $C/bld_du.out || { st "du gate not PASS: STOP"; cat $C/bld_du.out >> $W/status; exit 1; }; st "B $(md5sum < $B | cut -c1-32)"
FS="rad_vet/face_surface=true rad_vet/face_donor_both=true"
run() { local n=$1 b=$2; shift 2; local D=$W/runs/$n; mkdir -p $D; cd $D; st "$n start $(md5sum < $b | cut -c1-8) $N"
 srun --overlap --jobid=$H -w $N -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -J smi nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -l 5 > smi.txt 2>/dev/null & local sp=$!
 OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 90 -J nf_$n env -u VET_SEG_RAMP -u STEADYRAYS -u NOLINE1 -u SWEEPS1 -u HOLD -u LINE1 -u LINE2 -u LINEW -u WSTEP KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $b -d $D "$@" < /dev/null > log 2>&1; local rc=$?; kill $sp 2>/dev/null
 st "$n done rc=$rc CW $(grep -c 'CLEAN WARNING' log) RETRY $(grep -c '^DT_RETRY' log) FATAL $(grep -c FATAL log) STUDY $(grep -c STUDY log) FS [$(grep -o "face_surface[^)]*)\|face_surface *= *[a-z]*" log | head -1)] $(grep '^elapsed=' log | tail -1)"; }
FS="$FS rad_vet/closure_c1_line=false rad_vet/ray_foot=overlap rad_vet/ray_cut_r=0.003"
T=$C/runs/t9fin6; R=$T/rst/t9l62.00015.rst; c=32253
K="rad_vet/face_average=depth rad_vet/face_opacity_x1=arithmetic rad_vet/face_pressure_lat=depth rad_vet/advect_face=hydro rad_vet/flux_cone=true rad_vet/lz_return=star hydro/wb_ext_ref=false time/dt_retry=true rad_vet/verbose=1 time/ndiag=1 time/tlim=1e30 output6/dt=0 output7/dt=0"
E3="output3/variable=vet_e output3/id=vet_e output3/dt=0 output3/dcycle=1 output3/bin_double=true"
L2="output2/dt=0 output2/dcycle=1000000 output9/variable=vet output9/id=vet output9/dt=1e30 output9/bin_double=false"
chk() { grep -q 'overlap needs\|FATAL' $W/runs/$1/log && { st "$1 FATAL: $(grep -m1 'FATAL\|overlap needs' $W/runs/$1/log | cut -c1-200): STOP"; exit 1; }; grep -q 'ray_cut_r = 0.01' $W/runs/$1/log && { st "$1 ray_cut_r 0.01: STOP"; exit 1; }; return 0; }
run t9C $B -r $R -i $W/t9deck.athinput $K time/nlim=$((c+120)) $E3 $L2 output5/dt=1e30 $FS; chk t9C
run t9CL $B -r $(ls -t $W/runs/t9C/rst/*.rst | head -1) -i $W/t9deck.athinput $K time/nlim=$((c+300)) $E3 $L2 output5/dt=1e30 $FS; chk t9CL; st "T9C COMPLETE"
run t9v $B -r $R -i $W/t9deck.athinput $K rad_vet/verbose=2 time/nlim=$((c+3)) $E3 output2/dt=1e30 output9/dt=1e30 output5/dt=1e30 job/final_restart=false $FS
G=/resnick/groups/carnegie_poc/jingze/prod_c1_1124/bsg/rst_keep/bsg3d.00009.rst
run bC $B -r $G -i $W/bsg_evolved.athinput rad_vet/verbose=1 job/final_restart=false $FS; chk bC; st "BSG COMPLETE"
ZK="time/nlim=60 time/ndiag=1 output2/dt=1e30 output3/variable=vet_e output3/dt=0 output3/dcycle=1 output3/bin_double=true output5/dt=1e30 output5/dcycle=100000 output6/dt=1e30 output7/dt=1e30 rad_vet/advect_face=hydro hydro/wb_ext_ref=true rad_vet/lz_return=star rad_vet/newton_conv_max=1e-7 rad_vet/face_average=depth rad_vet/verbose=1"
run zB $B -i $W/zdeck.athinput $ZK rad_vet/face_surface=true rad_vet/face_donor_both=true rad_vet/ray_cut_r=0.003; rm -f $W/runs/zB/rst/*.rst; chk zB
run zC $B -i $W/zdeck.athinput $ZK $FS; rm -f $W/runs/zC/rst/*.rst; chk zC; st "ALL COMPLETE"
