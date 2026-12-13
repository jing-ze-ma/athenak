#!/bin/bash
# orion 09i123: build sc01 = study-sstprobe-mb01 d39122730 on 02-09; one probe run AVG_SSTD=1, c6_1212/t9l62.athinput, layout as c333 MEM50 T0 (4 ranks, full production mesh), steady_n=5, nlim=0
W=/resnick/scratch/jingze/sst123_1213 C=/resnick/scratch/jingze/cand4_1209 R=/resnick/scratch/jingze/rd_1208/src H=9739272 N=hpc-sm-02-09
st() { echo "$(date '+%F %T') $*" >> $W/status; }
t=sc01 s=d39122730; [ -e $C/$t ] && { st "tag $t exists: STOP"; exit 1; }
git -C $R worktree add -q --detach $C/$t $s && cp -a $C/em/kokkos $C/$t/ || { st "$t worktree failed"; exit 1; }
[ "$(git -C $C/$t rev-parse --short=9 HEAD)" = $s ] || { st "$t HEAD mismatch"; exit 1; }
cd $C; ./bld.sh $t $s $H $N > bld_$t.out 2>&1; cat bld_$t.out >> $W/status; grep -q "GATE PASS" bld_$t.out || { st "$t gate FAIL: STOP"; exit 1; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
DK=/resnick/scratch/jingze/c6_1212/t9l62.athinput
OFF=$(grep -o '^<output[0-9]*>' $DK | tr -d '<>' | grep -vx 'output1\|output4' | sed 's/$/\/dcycle=0/' | tr '\n' ' ')
D=$W/P; mkdir -p $D; cd $D; st "probe start: binary $(md5sum < $C/bin/athena_fv_sc01_d39122730 | cut -c1-32) deck $(md5sum < $DK | cut -c1-32)"
OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 20 -J sst123 env AVG_SSTD=1 KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $C/bin/athena_fv_sc01_d39122730 -i $DK -d $D time/ndiag=1 output1/dcycle=1 $OFF rad_vet/verbose=0 rad_vet/steady_n=5 time/nlim=0 < /dev/null > $W/log 2>&1
st "probe rc=$? FATAL $(grep -ac 'FATAL ERROR' $W/log)"; grep -a "steady pass\|AVG_SSTD\|CLEAN" $W/log > $W/probe_grep.txt; st "RUN57 COMPLETE $(wc -l < $W/probe_grep.txt) lines"
