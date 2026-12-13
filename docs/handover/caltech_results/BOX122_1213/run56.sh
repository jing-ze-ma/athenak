#!/bin/bash
# orion 09i122: build fb01 = flip0-bsgfdbg cfbd06fc4 (on 02-09 now); B1 after RUN55: BSGF rst 00043 (cycle 30000), 18 cycles, watch-run deck + keys, FLIP0B="30001 30018 93 99 195 203 150 162", vet_e every cycle; grep FLIP0B; box s per window; vet_e deleted after (box E kept)
W=/resnick/scratch/jingze/box122_1213 L=/resnick/scratch/jingze/long_1212 C=/resnick/scratch/jingze/cand4_1209 R=/resnick/scratch/jingze/rd_1208/src H=9739272 N=hpc-sm-02-09
st() { echo "$(date '+%F %T') $*" >> $W/status; }
t=fb01 s=cfbd06fc4; [ -e $C/$t ] && { st "tag $t exists: STOP"; exit 1; }
git -C $R worktree add -q --detach $C/$t $s && cp -a $C/em/kokkos $C/$t/ || { st "$t worktree failed"; exit 1; }
[ "$(git -C $C/$t rev-parse --short=9 HEAD)" = $s ] || { st "$t HEAD mismatch"; exit 1; }
cd $C; ./bld.sh $t $s $H $N > bld_$t.out 2>&1; cat bld_$t.out >> $W/status; grep -q "GATE PASS" bld_$t.out || { st "$t gate FAIL: STOP"; exit 1; }
until grep -q "RUN55 COMPLETE" /resnick/scratch/jingze/bsgpatch_1213/status 2>/dev/null; do sleep 60; done
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
DK=/resnick/groups/carnegie_poc/jingze/prod_c1_1124/bsg/deck.athinput
KB="rad_vet/face_surface=true rad_vet/face_donor_both=true rad_vet/verbose=1 rad_vet/closure_consistency=false rad_vet/clean_stag_fwb=false rad_vet/clean_stag_fwb_ring=false"
OUT="output2/dt=1e30 output2/dcycle=0 output3/dt=1e30 output3/dcycle=0 output6/variable=vet_e output6/id=vet_e output6/dt=0 output6/dcycle=1 output6/bin_double=true output7/dt=1e30 output7/dcycle=0 output5/dt=0 output5/dcycle=0 job/final_restart=false time/tlim=1e30 time/ndiag=1 time/nlim=30018"
D=$W/B1; mkdir -p $D; st "B1 start"
OMPI_MCA_io=romio321 FLIP0B="30001 30018 93 99 195 203 150 162" srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 40 -J b122 --export=ALL env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 FLIP0B="30001 30018 93 99 195 203 150 162" $C/bin/athena_fv_fb01_cfbd06fc4 -r $L/runs/BSGF/rst/bsg3d.00043.rst -i $DK -d $D $OUT $KB < /dev/null > $D/log 2>&1
st "B1 rc=$? FATAL $(grep -ac 'FATAL ERROR' $D/log) $(grep -a '^elapsed=' $D/log | tail -1) FLIP0B lines $(grep -ac '^FLIP0B' $D/log)"
grep -a '^FLIP0B' $D/log > $W/flip0b_B1.txt; grep -a 'CLEAN WARNING\|CLEAN CLAMP' $D/log > $W/clean_B1.txt
srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=150G --gres=none -t 40 bash -c "cd $W; python3 -I boxs.py $D 30000 > boxs_B1.out 2>&1"; st "B1 box: $(tr '\n' ' ' < $W/boxs_B1.out | cut -c1-400)"
rm -rf $D/bin; st "B1 vet_e deleted (box E kept in box_E.npz)"; st "RUN56 COMPLETE"
