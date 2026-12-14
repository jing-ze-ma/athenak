#!/bin/bash
# flip1 (Claude Opus 5.5 for Jing-Ze Ma): decisive t9 shallow-flip candidate test ON THE REAL STATE.
# T9NF rst 00014 (cycle 5000; rule (b) ~1000-1200 flips per 8-cycle window at shells >= 160, r1 -0.87; 09i112
# rerun bitwise, so any arm difference is the arm). 24 cycles per arm, vet_e every cycle, then winflip2 + r1.
# Arms (same rst, same deck, same node/GPU count, interleaved):
#   base : ci92 binary fe7ac067b (control, must reproduce ~1100/window)
#   telA : fe7ac067b + 290853070 (bundle flip1_ci92_telA_290853070.bundle) rad_vet/telegraph_thin_limit=true
#   toff : the telA binary, key off (must be bitwise base)
#   w0   : ci92, rad_vet/closure_w_c0=1e30 rad_vet/closure_w_c1=2e30 (thin share off; diagnostic, fails accuracy)
#   rm0  : ci92, rad_vet/closure_ray_min=0 (rays' closure share switch off; diagnostic)
# (half dt is DONE: 09i113, flips persist per step, 4514 in 36 half steps.)
# Smoke rule: each binary with its keys, time/nlim=5003, before the 24-cycle arms; report the smoke job.
W=/resnick/scratch/jingze/flip1_t9 L=/resnick/scratch/jingze/long_1212 C=/resnick/scratch/jingze/cand4_1209
V=/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean DK=/resnick/scratch/jingze/c5l_1211/deck.athinput
B0=$C/bin/athena_fv_ci92_fe7ac067b BT=${BT:?build fe7ac067b + bundle 290853070 like ci92 and set BT}
H=${H:?holder job} N=${N:?node}; NL=${NL:-5024}; mkdir -p $W
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
OUT="output2/dt=1e30 output2/dcycle=0 output3/dt=1e30 output3/dcycle=0 output6/variable=vet_e output6/id=vet_e output6/dt=0 output6/dcycle=1 output6/bin_double=true output7/dt=1e30 output7/dcycle=0 output9/dt=1e30 output9/dcycle=0 output5/dt=0 output5/dcycle=0 job/final_restart=false time/tlim=1e30 time/ndiag=1 time/nlim=$NL"
K0="rad_vet/face_surface=false rad_vet/face_donor_both=false rad_vet/verbose=1 rad_vet/cone_residual=false"
arm() { local n=$1 b=$2; shift 2; local D=$W/$n; rm -rf $D; mkdir -p $D
  OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 40 -J f1_$n \
    env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $b -r $L/runs/T9NF/rst/t9l62.00014.rst -i $DK -d $D $OUT $K0 "$@" < /dev/null > $D/log 2>&1
  echo "$n rc=$? FATAL $(grep -ac 'FATAL ERROR' $D/log) CW $(grep -ac 'CLEAN WARNING' $D/log) RETRY $(grep -ac DT_RETRY $D/log) $(grep -a '^elapsed=' $D/log | tail -1)"; }
arm base $B0; arm telA $BT rad_vet/telegraph_thin_limit=true; arm w0 $B0 rad_vet/closure_w_c0=1e30 rad_vet/closure_w_c1=2e30
arm rm0 $B0 rad_vet/closure_ray_min=0; arm toff $BT
# analysis (CPU): winflip2.py (rule (b), < 160 / >= 160 per window) + the r1 filter of flip1 wf3.py (orion stag2/flip1/wf3.py)
for n in base telA w0 rm0 toff; do python3 -u $W/../flip112_1212/winflip2.py $W/$n 5000 | tail -2 | sed "s/^/$n /"; python3 -u $W/wf3.py $W/$n $V 5001 | sed "s/^/$n /"; done
# Decision: a candidate cures if >= 160 flips drop >= 10x vs base with r1-period-2 cells -> 0 and no new FATAL/CW;
# then (only then) run its order_time / order_time_mixed gate (gatepar --base). Delete $W/*/bin after.
