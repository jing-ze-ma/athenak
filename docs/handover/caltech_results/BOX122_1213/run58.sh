#!/bin/bash
# orion 09i124/125 arm B2 (fb01 built in run56): rst 00043, 64 cycles, FLIP0B 30030-30064, vet_e + vet_vet every cycle; was 09i122: build fb01 = flip0-bsgfdbg cfbd06fc4 (on 02-09 now); B1 after RUN55: BSGF rst 00043 (cycle 30000), 18 cycles, watch-run deck + keys, FLIP0B="30030 30064 93 99 195 203 150 162", vet_e every cycle; grep FLIP0B; box s per window; vet_e deleted after (box E kept)
W=/resnick/scratch/jingze/box122_1213 L=/resnick/scratch/jingze/long_1212 C=/resnick/scratch/jingze/cand4_1209 R=/resnick/scratch/jingze/rd_1208/src H=9739272 N=hpc-sm-02-09
st() { echo "$(date '+%F %T') $*" >> $W/status; }
until grep -q "RUN57 COMPLETE\|STOP" /resnick/scratch/jingze/sst123_1213/status 2>/dev/null; do sleep 60; done
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
DK=/resnick/groups/carnegie_poc/jingze/prod_c1_1124/bsg/deck.athinput
KB="rad_vet/face_surface=true rad_vet/face_donor_both=true rad_vet/verbose=1 rad_vet/closure_consistency=false rad_vet/clean_stag_fwb=false rad_vet/clean_stag_fwb_ring=false"
OUT="output2/dt=1e30 output2/dcycle=0 output3/dt=1e30 output3/dcycle=0 output6/variable=vet_e output6/id=vet_e output6/dt=0 output6/dcycle=1 output6/bin_double=true output7/variable=vet_vet output7/id=vet_vet output7/dt=0 output7/dcycle=1 output7/bin_double=true output5/dt=0 output5/dcycle=0 job/final_restart=false time/tlim=1e30 time/ndiag=1 time/nlim=30064"
D=$W/B2; mkdir -p $D; st "B2 start"
OMPI_MCA_io=romio321 FLIP0B="30030 30064 93 99 195 203 150 162" srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 40 -J b124 --export=ALL env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 FLIP0B="30030 30064 93 99 195 203 150 162" $C/bin/athena_fv_fb01_cfbd06fc4 -r $L/runs/BSGF/rst/bsg3d.00043.rst -i $DK -d $D $OUT $KB < /dev/null > $D/log 2>&1
st "B2 rc=$? FATAL $(grep -ac 'FATAL ERROR' $D/log) $(grep -a '^elapsed=' $D/log | tail -1) FLIP0B lines $(grep -ac '^FLIP0B' $D/log)"
grep -a '^FLIP0B' $D/log > $W/flip0b_B2.txt; grep -a 'CLEAN WARNING\|CLEAN CLAMP' $D/log > $W/clean_B2.txt
srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=150G --gres=none -t 40 bash -c "cd $W; python3 -I boxs.py $D 30000 > boxs_B2.out 2>&1; mv box_E.npz box_E_B2.npz; mv box_s.txt box_s_B2.txt; python3 -I boxvv.py $D > boxvv_B2.out 2>&1"; st "B2 box: $(tr '\n' ' ' < $W/boxs_B2.out | cut -c1-400)"
rm -rf $D/bin; st "B2 vet_e + vet_vet deleted (box cuts kept)"; st "RUN58 COMPLETE"
