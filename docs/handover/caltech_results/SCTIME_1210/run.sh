#!/bin/bash
# timing of study-scfoot (orion 09gb, USER wants it soon): evolved t9l62, 512x256x512, 4 H200, serial arms on ONE node. run.sh HOLDER NODE BIN BLDFILE ARM...   ARM = name:nlim_cycles:ENV1,ENV2
H=$1 N=$2 B=$3 BF=$4; shift 4; W=/resnick/scratch/jingze/scf_1209; C=/resnick/scratch/jingze/cand4_1209; R=$C/runs/t9fin6/rst/t9l62.00015.rst; c=32253
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
st() { echo "$(date '+%F %T') $*" >> $W/status; }
until grep -q 'BLD DONE' $BF; do sleep 2; done; grep -q 'GATE PASS' $BF || { st "gate not PASS: STOP"; exit 1; }
K="rad_vet/face_average=depth rad_vet/face_opacity_x1=arithmetic rad_vet/face_pressure_lat=depth rad_vet/advect_face=hydro rad_vet/flux_cone=true rad_vet/lz_return=star hydro/wb_ext_ref=false time/dt_retry=true rad_vet/verbose=1 time/ndiag=1 time/tlim=1e30"
O=$(awk '/^<output[0-9]+>/{o=substr($1,2,length($1)-2)} /^file_type/{if ($3=="bin"||$3=="rst") print o"/dt=1e30"}' /resnick/groups/carnegie_poc/jingze/rcgpu_1208/decks/t9l62_C_trunk.athinput)
for a in "$@"; do IFS=: read n k ev <<< $a; X=""; [[ $n == c_* ]] && X="output3/variable=vet_e output3/dcycle=1 output3/bin_double=true"; D=$W/runs/$n; mkdir -p $D; cd $D; cp /resnick/groups/carnegie_poc/jingze/rcgpu_1208/decks/t9l62_C_trunk.athinput deck.athinput; st "$n start $(md5sum < $B | cut -c1-8) $N env [$ev]"
srun --overlap --jobid=$H -w $N -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -J smi nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -l 2 > smi.txt 2>/dev/null & sp=$!
OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 60 -J scf_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 ${ev//,/ } $W/envwrap.sh $B -r $R -i deck.athinput $O $X $K time/nlim=$((c+k)) -d $D < /dev/null > log 2>&1; r=$?; kill $sp; find $D -type f -name '*.rst' -delete; [[ $n == c_* ]] || find $D -type f -name '*.bin' -delete
st "$n done rc=$r CW $(grep -c 'CLEAN WARNING' log) RETRY $(grep -c '^DT_RETRY' log) $(grep '^elapsed=' log | tail -1)"; done; st "SET DONE ($*)"
