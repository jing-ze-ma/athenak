#!/bin/bash
# orion 09i119: build wd01 = flip0-wdbg 0ecb6d0ee on 02-04 (after RUN52b); W1 from T9NF rst 00014, 18 cycles, T9NF chain keys, vet_e every cycle; winflip2; FLIP0W lines
W=/resnick/scratch/jingze/w119_1213 L=/resnick/scratch/jingze/long_1212 C=/resnick/scratch/jingze/cand4_1209 R=/resnick/scratch/jingze/rd_1208/src H=9918211 N=hpc-sm-02-04
st() { echo "$(date '+%F %T') $*" >> $W/status; }
until grep -q "RUN52b COMPLETE" /resnick/scratch/jingze/mem50_1212/status; do sleep 30; done
t=wd01 s=0ecb6d0ee; [ -e $C/$t ] && { st "tag $t exists: STOP"; exit 1; }
git -C $R worktree add -q --detach $C/$t $s && cp -a $C/em/kokkos $C/$t/ || { st "$t worktree failed"; exit 1; }
[ "$(git -C $C/$t rev-parse --short=9 HEAD)" = $s ] || { st "$t HEAD mismatch"; exit 1; }
cd $C; ./bld.sh $t $s $H $N > bld_$t.out 2>&1; cat bld_$t.out >> $W/status; grep -q "GATE PASS" bld_$t.out || { st "$t gate FAIL: STOP"; exit 1; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
OUT="output2/dt=1e30 output2/dcycle=0 output3/dt=1e30 output3/dcycle=0 output6/variable=vet_e output6/id=vet_e output6/dt=0 output6/dcycle=1 output6/bin_double=true output7/dt=1e30 output7/dcycle=0 output9/dt=1e30 output9/dcycle=0 output5/dt=0 output5/dcycle=0 job/final_restart=false time/tlim=1e30 time/ndiag=1"
D=$W/W1; mkdir -p $D; st "W1 start"
OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 30 -J w119 env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $C/bin/athena_fv_wd01_0ecb6d0ee -r $L/runs/T9NF/rst/t9l62.00014.rst -i /resnick/scratch/jingze/c5l_1211/deck.athinput -d $D $OUT rad_vet/face_surface=false rad_vet/face_donor_both=false rad_vet/verbose=1 rad_vet/cone_residual=false time/nlim=5018 < /dev/null > $D/log 2>&1
st "W1 rc=$? FATAL $(grep -ac 'FATAL ERROR' $D/log) $(grep -a '^elapsed=' $D/log | tail -1) FLIP0W lines $(grep -ac FLIP0W $D/log)"
srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=100G --gres=none -t 30 bash -c "cd $W; python3 -I winflip2.py $D 5000 > winflip_W1.txt 2>&1; grep -a FLIP0W $D/log > flip0w_W1.txt"; st "W1 flips: $(tail -1 $W/winflip_W1.txt)"
rm -rf $D/bin; st "W1 vet_e deleted (counted)"; st "RUN54 COMPLETE"
