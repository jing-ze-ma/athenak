#!/bin/bash
# orion 09i116 (MEM50, measurement only) on 02-04 (holder 9918211, exclusive): build mb01 (2347c5273 = T0) + ml01 (7e7018583 = L2 + L1 key); t9 then bsg: T0, L2, L1 (hrflux_rays_td_inplace=true), L1h (+ time/dt_retry_host=true), T0; fresh, 40 cycles, verbose 0, outputs off after cycle 0
W=/resnick/scratch/jingze/mem50_1212 C=/resnick/scratch/jingze/cand4_1209 R=/resnick/scratch/jingze/rd_1208/src H=9918211 N=hpc-sm-02-04
st() { echo "$(date '+%F %T') $*" >> $W/status; }
mk() { local t=$1 s=$2; [ -e $C/$t ] && { st "tag $t exists: STOP"; return 1; }
 git -C $R worktree add -q --detach $C/$t $s && cp -a $C/em/kokkos $C/$t/ || { st "$t worktree failed"; return 1; }
 [ "$(git -C $C/$t rev-parse --short=9 HEAD)" = $s ] || { st "$t HEAD mismatch"; return 1; }
 cd $C; ./bld.sh $t $s $H $N > bld_$t.out 2>&1; cat bld_$t.out >> $W/status; grep -q "GATE PASS" bld_$t.out || { st "$t gate FAIL: STOP"; return 1; }; }
mk mb01 2347c5273 || exit 1; mk ml01 7e7018583 || exit 1
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
off() { grep -o '^<output[0-9]*>' $1 | tr -d '<>' | grep -vx 'output1\|output4' | sed 's/$/\/dcycle=0/' | tr '\n' ' '; }
run() { local n=$1 b=$2 dk=$3; shift 3; local D=$W/run_$n; mkdir -p $D; cd $D; st "$n start $(md5sum < $b | cut -c1-8) deck $(md5sum < $dk | cut -c1-8) $*"
 srun --overlap --jobid=$H -w $N -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -J smi52 nvidia-smi --query-gpu=timestamp,index,memory.used --format=csv,noheader,nounits -lms 2000 > $W/smi_$n.txt 2>/dev/null & local sp=$!
 OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 30 -J m52_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $b -i $dk -d $D time/ndiag=1 output1/dcycle=1 $(off $dk) rad_vet/verbose=0 "$@" time/nlim=40 < /dev/null > $W/log_$n 2>&1; local rc=$?; kill $sp 2>/dev/null
 st "$n done rc=$rc FATAL $(grep -ac 'FATAL ERROR' $W/log_$n) $(grep -a '^elapsed=' $W/log_$n | tail -1)"; }
T0=$C/bin/athena_fv_mb01_2347c5273 ML=$C/bin/athena_fv_ml01_7e7018583
for s in t9:/resnick/scratch/jingze/c6_1212/t9l62.athinput bsg:/resnick/scratch/jingze/c6_1212/bsg_n2.athinput; do p=${s%%:*} dk=${s#*:}
 run ${p}_T0a $T0 $dk; run ${p}_L2 $ML $dk; run ${p}_L1 $ML $dk rad_vet/hrflux_rays_td_inplace=true; run ${p}_L1h $ML $dk rad_vet/hrflux_rays_td_inplace=true time/dt_retry_host=true; run ${p}_T0b $T0 $dk; done
srun --overlap --jobid=$H -w $N -N1 -n1 -c1 --mem=1G --gres=none -t 5 free -g > $W/free_end.txt 2>&1
st "RUN52 COMPLETE"
