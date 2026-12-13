#!/bin/bash
# orion 09i118 SPEED7 on 01-15 after RUN51 (02-04 is needed by BSGF ~04:30): build spB1 (f356f84a3), spE1 (f8f216975), spT1 (cbebda5d2);
# t9: OT B E T B, bsg: B E T B (fresh, nlim 40, outputs off, verbose 1); B vs E bitwise (hst + CLEAN); nsys all ranks B E T on t9, nlim 32, k65 vs B + syn
W=/resnick/scratch/jingze/speed7_1212 C=/resnick/scratch/jingze/cand4_1209 R=/resnick/scratch/jingze/rd_1208/src H=9857379 N=hpc-sm-01-15 S=/resnick/scratch/jingze/speedc6_1212
st() { echo "$(date '+%F %T') $*" >> $W/status; }
until grep -q "RUN51 COMPLETE\|STOP" /resnick/scratch/jingze/fsarm_1212/status 2>/dev/null; do sleep 60; done
mk() { local t=$1 s=$2; [ -e $C/$t ] && { st "tag $t exists: STOP"; return 1; }
 git -C $R worktree add -q --detach $C/$t $s && cp -a $C/em/kokkos $C/$t/ || { st "$t worktree failed"; return 1; }
 [ "$(git -C $C/$t rev-parse --short=9 HEAD)" = $s ] || { st "$t HEAD mismatch"; return 1; }
 cd $C; ./bld.sh $t $s $H $N > bld_$t.out 2>&1; cat bld_$t.out >> $W/status; grep -q "GATE PASS" bld_$t.out || { st "$t gate FAIL: STOP"; return 1; }; }
mk spB1 f356f84a3 || exit 1; mk spE1 f8f216975 || exit 1; mk spT1 cbebda5d2 || exit 1
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
off() { grep -o '^<output[0-9]*>' $1 | tr -d '<>' | grep -vx 'output1\|output4' | sed 's/$/\/dcycle=0/' | tr '\n' ' '; }
run() { local n=$1 b=$2 dk=$3 nl=$4 pre=$5; shift 5; local D=$W/run_$n; mkdir -p $D; cd $D; st "$n start $(md5sum < $b | cut -c1-8) deck $(md5sum < $dk | cut -c1-8)"
 srun --overlap --jobid=$H -w $N -N1 -n1 -c1 --mem=1G --gres=gpu:nvidia_h200:4 -J smi53 nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -lms 2000 > $W/smi_$n.txt 2>/dev/null & local sp=$!
 OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 40 -J s7_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $pre $b -i $dk -d $D time/ndiag=1 output1/dcycle=1 $(off $dk) "$@" time/nlim=$nl < /dev/null > $W/log_$n 2>&1; local rc=$?; kill $sp 2>/dev/null
 st "$n done rc=$rc FATAL $(grep -ac 'FATAL ERROR' $W/log_$n) $(grep -a '^elapsed=' $W/log_$n | tail -1)"; }
OT=$C/bin/athena_fv_ot510_510d9111c B=$C/bin/athena_fv_spB1_f356f84a3 E=$C/bin/athena_fv_spE1_f8f216975 T=$C/bin/athena_fv_spT1_cbebda5d2
T9=/resnick/scratch/jingze/c6_1212/t9l62.athinput BS=/resnick/scratch/jingze/c6_1212/bsg_n2.athinput V="rad_vet/verbose=1"
run t9_OT $OT /resnick/scratch/jingze/c5l_1211/deck.athinput 40 "" rad_vet/newton_conv_max=1e-7 $V
run t9_B1 $B $T9 40 "" $V; run t9_E $E $T9 40 "" $V; run t9_T $T $T9 40 "" $V; run t9_B2 $B $T9 40 "" $V
run bsg_B1 $B $BS 40 "" $V; run bsg_E $E $BS 40 "" $V; run bsg_T $T $BS 40 "" $V; run bsg_B2 $B $BS 40 "" $V
for p in t9 bsg; do for h in user hydro; do f=$(ls $W/run_${p}_B1/*.$h.hst); g=$(ls $W/run_${p}_E/*.$h.hst); cmp -s $f $g && st "$p $h hst B1 vs E BITWISE" || st "$p $h hst B1 vs E DIFF"; done
 diff -q <(grep -a '^CLEAN' $W/log_${p}_B1 | grep -v 'CLEAN FOOT light') <(grep -a '^CLEAN' $W/log_${p}_E | grep -v 'CLEAN FOOT light') >/dev/null && st "$p CLEAN B1 vs E identical" || st "$p CLEAN B1 vs E DIFF"; done
for a in B E T; do eval b=\$$a; mkdir -p $W/ns_$a; cd $W/ns_$a; OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 40 -J s7ns_$a env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $W/allnsys.sh $b -i $T9 -d $W/ns_$a time/ndiag=1 output1/dcycle=1 $(off $T9) $V time/nlim=32 < /dev/null > $W/ns_$a/log 2>&1; st "ns_$a rc=$? sqlite $(ls $W/ns_$a/*.sqlite 2>/dev/null | wc -l)"; done
srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=100G --gres=none -t 60 bash -c "for a in B E T; do cd $W/ns_\$a; for r in 0 1 2 3; do python3 -I $S/syn.py rep_r\$r.sqlite LzTotal 21 > syn_r\$r.txt 2>&1; done; nsys stats -r cuda_gpu_kern_sum -f csv -o kern rep_r0.sqlite > /dev/null 2>&1; done; python3 -I $S/k65.py $W/ns_E/rep_r0.sqlite $W/ns_B/rep_r0.sqlite > $W/k65_E_B.txt 2>&1; python3 -I $S/k65.py $W/ns_T/rep_r0.sqlite $W/ns_B/rep_r0.sqlite > $W/k65_T_B.txt 2>&1" >> $W/status 2>&1
st "RUN53 COMPLETE"
