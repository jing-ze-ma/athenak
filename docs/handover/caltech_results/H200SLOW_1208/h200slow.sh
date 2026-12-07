#!/bin/bash
# h200slow.sh (TASK 08s): t9l62 rst 5986 -> nlim 6006 on holder 9587085 (4 H200, prod srun line + launcher modules), serial; after cp8p.sh (08p) and the arm-7 build/gate
# Pass A: arms 1-8, no tool. Pass B: arms 1, 2, 7 + the arm where the time jumps, Kokkos Tools simple kernel timer on rank 0 (kt_wrap.sh)
J=/resnick/groups/carnegie_poc/jingze; X=$J/cprod_1208/h200slow; BD=$J/wt_orion1121/bin; HJ=9587085; ND=hpc-sm-02-04; WPID=302514
RS=$J/panel_c42_1207/rstchk/t9l62; R=$RS/t9l62.00002.rst; NL=6006
st() { echo "$(date '+%F %T') $*" >> $X/status; }
DL=$(date -d "2026-12-08 09:45" +%s)   # hard stop: 9587085 free by 12-08 10:30 PST
ck() { [ $(date +%s) -gt $DL ] && { st "guard: 12-08 09:45 passed (9587085 must be free by 10:30): STOP before the next run"; exit 2; }; }
declare -A BN=([1]=athena_hrfC3_9c640f52d [2]=athena_hrfC44LB2_b104adbfb [3]=athena_hrfC44LB2_b104adbfb [4]=athena_hrfC44LB2_b104adbfb [5]=athena_hrfC41_49ee89997 [6]=athena_hrfC421_ab53033cd [7]=athena_hrfC44nsLB2_81ba536dd [8]=athena_hrfCPLB2_10602d5d2)
declare -A EX=([3]="rad_vet/hrflux_pass_contract=false" [4]="time/dt_retry=false")
st "H200SLOW waiter start pid $$: waiting for cp8p.sh (pid $WPID) and BLD7 DONE"
while kill -0 $WPID 2>/dev/null; do ck; sleep 120; done
until grep -q "BLD7 DONE" $J/cprod_1208/bld7.out 2>/dev/null; do ck; sleep 60; done
grep -q "GATE PASS hrfC44nsLB2:" $J/cprod_1208/bld7.out || { st "guard: arm 7 gate not PASS: arm 7 left out"; unset BN[7]; }
H=$J/orion_runs_1121/h200chk; for f in bsg3d.hydro.hst bsg3d.user.hst; do st "arm7 gate hst $f vs C4.4 LB2: $(cmp -s $H/GATE_hrfC44nsLB2/a/$f $H/GATEC_hrfC44LB2/a/$f && echo SAME || echo DIFF)"; done
r=$(squeue -h -j $HJ -o '%T %N'); [ "$r" = "RUNNING $ND" ] || { st "guard: holder $HJ is '$r': STOP"; exit 1; }
[ -f $R ] || { st "guard: $R missing: STOP"; exit 1; }
arun() { local p=$1 a=$2 bn=${BN[$2]} BX=$BD/${BN[$2]} d=$X/$1/arm$2 W=""; mkdir -p $d; cd $d; cp $RS/t9l62_C.athinput .
  [ $p = B ] && W=$X/kt_wrap.sh
  local K="time/nlim=$NL time/ndiag=1 job/final_restart=false ${EX[$a]}"; for o in $(awk '/^<output[0-9]+>/{o=substr($1,2,length($1)-2)} /^file_type/{if ($3=="bin"||$3=="rst") print o}' t9l62_C.athinput); do K="$K $o/dt=1e30"; done
  echo "$(date '+%F %T') pass $p arm $a $bn holder $HJ node $ND BIN $(cut -c1-32 $BX.md5) prov $(head -1 $BX.prov) $(grep VET_VGD $BX.prov) rst $R deck $(md5sum < t9l62_C.athinput | cut -c1-8) K: $K ${W:+tool: kp_kernel_timer rank 0}" > run.log
  ( . /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load cuda/12.2.1-gcc-11.3.1-sdqrj2e hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1   # as prodc_1207/launcher.sh
    st "pass $p arm $a $bn start"
    OMPI_MCA_io=romio321 srun --overlap --jobid=$HJ -w $ND -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 60 -J hs_${p}$a env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $W $BX -r $R -i t9l62_C.athinput $K -d $d < /dev/null > log 2>&1; rc=$?
    echo "$(date '+%F %T') rc=$rc end: $(grep -hoE 'Terminating on [a-z ]+' log | head -1) CW $(grep -c 'CLEAN WARNING' log) FATAL $(grep -c '### FATAL' log) DT_RETRY $(grep -c 'DT_RETRY' log) last: $(grep '^elapsed=' log | tail -1)" >> run.log )
  find $d \( -name '*.rst' -o -name '*.bin' \) -delete
  st "pass $p arm $a done: $(tail -1 $d/run.log | cut -c1-170)"; }
spc() { awk '/^elapsed=/{split($1,e,"="); split($2,c,"="); if (c[2]==5991) a=e[2]; if (c[2]==6006) b=e[2]} END{if (a!="" && b!="") printf "%.6f", (b-a)/15; else print "nan"}' $X/A/arm$1/log; }
st "Pass A start"
for a in 1 2 3 4 5 6 7 8; do [ -n "${BN[$a]}" ] || continue; ck; arun A $a; done
declare -A T; for a in 1 2 3 4 5 6; do T[$a]=$(spc $a); done
st "Pass A s/cycle 5991-6006: $(for a in 1 2 3 4 5 6 7 8; do echo -n "arm$a=$(spc $a) "; done)"
J5=$(python3 -c "
t={k:float(v) for k,v in dict(a.split('=') for a in '$(for a in 1 2 3 4 5 6; do echo -n "$a=${T[$a]} "; done)'.split()).items()}
seq=[('5',t['5']/t['1']),('6',t['6']/t['5'])]
j=[a for a,r in seq if r>1.05]
if j: print(j[0])
else:
  d=max(('3','4'),key=lambda a:abs(t[a]/t['2']-1)); print(d if abs(t[d]/t['2']-1)>0.05 else '6')" 2>/dev/null || echo 6)
st "Pass B: jump arm = $J5 (rule: first of C3->C4.1 (5), C4.1->C4.2.1 (6) with > 5 % s/cycle step, else the one of 3/4 off arm 2 by > 5 %, else 6)"
for a in 1 2 7 $J5; do [ -n "${BN[$a]}" ] || continue; ck; arun B $a
  f=$(ls -t $X/B/arm$a/*.dat 2>/dev/null | head -1)
  if [ -n "$f" ]; then srun --overlap --jobid=$HJ -w $ND -N1 -n1 -c1 --mem=2G --gres=none -t 10 -J hs_kpr env LD_LIBRARY_PATH=$J/cprod_1208/kt_install/lib64:$LD_LIBRARY_PATH $J/cprod_1208/kt_install/bin/kp_reader $f > $X/B/arm$a/kp_reader.txt 2>&1; st "pass B arm $a kp_reader: $(wc -l < $X/B/arm$a/kp_reader.txt) lines"
  else st "pass B arm $a: no kernel-timer .dat"; fi
done
st "H200SLOW DONE"
