#!/bin/bash
# orion 09i131 B5: build rc01 = dbg-ci92-raychi ecb7a003e on 01-15; BSGF rst 00043, 64 cycles, watch-run deck + keys, vet_e every cycle + hydro_w/vet at 30064 (R_ph); whole-domain rule (b) per window (winflip2), CLEAN WARNING count, L_top at the end
W=/resnick/scratch/jingze/raychi_1213 L=/resnick/scratch/jingze/long_1212 C=/resnick/scratch/jingze/cand4_1209 R=/resnick/scratch/jingze/rd_1208/src H=9857379 N=hpc-sm-01-15
st() { echo "$(date '+%F %T') $*" >> $W/status; }
t=rc01 s=ecb7a003e; [ -e $C/$t ] && { st "tag $t exists: STOP"; exit 1; }
git -C $R worktree add -q --detach $C/$t $s && cp -a $C/em/kokkos $C/$t/ || { st "$t worktree failed"; exit 1; }
[ "$(git -C $C/$t rev-parse --short=9 HEAD)" = $s ] || { st "$t HEAD mismatch"; exit 1; }
cd $C; ./bld.sh $t $s $H $N > bld_$t.out 2>&1; cat bld_$t.out >> $W/status; grep -q "GATE PASS" bld_$t.out || { st "$t gate FAIL: STOP"; exit 1; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
DK=/resnick/groups/carnegie_poc/jingze/prod_c1_1124/bsg/deck.athinput
KB="rad_vet/face_surface=true rad_vet/face_donor_both=true rad_vet/verbose=1 rad_vet/closure_consistency=false rad_vet/clean_stag_fwb=false rad_vet/clean_stag_fwb_ring=false"
OUT="output2/dt=0 output2/dcycle=30064 output2/bin_double=true output3/dt=0 output3/dcycle=30064 output3/bin_double=true output6/variable=vet_e output6/id=vet_e output6/dt=0 output6/dcycle=1 output6/bin_double=true output7/dt=1e30 output7/dcycle=0 output5/dt=0 output5/dcycle=0 job/final_restart=false time/tlim=1e30 time/ndiag=1 time/nlim=30064"
D=$W/B5; mkdir -p $D; st "B5 start"
OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 40 -J b131 env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $C/bin/athena_fv_rc01_ecb7a003e -r $L/runs/BSGF/rst/bsg3d.00043.rst -i $DK -d $D $OUT $KB < /dev/null > $D/log 2>&1
st "B5 rc=$? FATAL $(grep -ac 'FATAL ERROR' $D/log) $(grep -a '^elapsed=' $D/log | tail -1) CW(non-restart) $(grep -a 'CLEAN WARNING' $D/log | grep -vc restart)"
srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=150G --gres=none -t 40 bash -c "cd $W; python3 -I /resnick/scratch/jingze/flip112_1212/winflip2.py $D 30000 > winflip_B5.txt 2>&1"; st "B5 flips: $(tail -2 $W/winflip_B5.txt | tr '\n' ' ')"
mkdir -p $W/B5_end; for f in $D/bin/*.hydro_w.*.bin $D/bin/*.vet.*.bin; do c=$(head -c 4096 $f | grep -ao 'cycle= *[0-9]*' | head -1 | grep -o '[0-9]*$'); [ "$c" = 30064 ] && mv $f $W/B5_end/; done
rm -rf $D/bin; st "B5 vet_e deleted (30064 end dumps kept)"; st "RUN61 COMPLETE"
