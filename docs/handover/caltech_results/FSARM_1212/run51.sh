#!/bin/bash
# 01-15: (1) COORD add: 32x32 patch with dt fixed at the parent's 51.5 (time/dt_fixed), 18 cycles; (2) orion 09i117: build fs01 = dbg-fsarm-ci92 ecdbbaf28; arms from T9NF rst 00014: A2' (dbg_fsarm=0), A4 (=2 stress side), A5 (=1 energy side), 18 cycles, vet_e every cycle; winflip2
W=/resnick/scratch/jingze/fsarm_1212 P=/resnick/scratch/jingze/patch114_1212 L=/resnick/scratch/jingze/long_1212 C=/resnick/scratch/jingze/cand4_1209 R=/resnick/scratch/jingze/rd_1208/src H=9857379 N=hpc-sm-01-15
st() { echo "$(date '+%F %T') $*" >> $W/status; }
cpu() { srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=100G --gres=none -t 60 bash -c "cd $W; export PYTHONDONTWRITEBYTECODE=1; $1"; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
KNF="rad_vet/face_surface=false rad_vet/face_donor_both=false rad_vet/verbose=1 rad_vet/cone_residual=false"
D=$W/Pfix; mkdir -p $D; st "Pfix start (patch, time/dt_fixed=51.5)"
srun --overlap --jobid=$H -w $N -N1 -n1 -c7 --mem=200G --gres=gpu:nvidia_h200:1 --mpi=pmix -t 30 -J fs_Pfix env OMP_NUM_THREADS=1 $C/bin/athena_fv_ci92_fe7ac067b -i $P/patch2/t9nf_p32_run.athinput -d $D output6/variable=vet_e output6/id=vet_e output6/dt=0 output6/dcycle=1 output6/bin_double=true time/ndiag=1 time/dt_fixed=51.5 $KNF time/nlim=18 < /dev/null > $D/log 2>&1
st "Pfix rc=$? FATAL $(grep -ac 'FATAL ERROR' $D/log) $(grep -a '^elapsed=' $D/log | tail -1)"; cpu "python3 -I winflip2.py $D 0 > winflip_Pfix.txt 2>&1"; st "Pfix flips: $(tail -2 winflip_Pfix.txt | tr '\n' ' ')"
t=fs01 s=ecdbbaf28; [ -e $C/$t ] && { st "tag $t exists: STOP"; exit 1; }
git -C $R worktree add -q --detach $C/$t $s && cp -a $C/em/kokkos $C/$t/ || { st "$t worktree failed"; exit 1; }
[ "$(git -C $C/$t rev-parse --short=9 HEAD)" = $s ] || { st "$t HEAD mismatch"; exit 1; }
cd $C; ./bld.sh $t $s $H $N > bld_$t.out 2>&1; cat bld_$t.out >> $W/status; grep -q "GATE PASS" bld_$t.out || { st "$t gate FAIL: STOP"; exit 1; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
OUT="output2/dt=1e30 output2/dcycle=0 output3/dt=1e30 output3/dcycle=0 output6/variable=vet_e output6/id=vet_e output6/dt=0 output6/dcycle=1 output6/bin_double=true output7/dt=1e30 output7/dcycle=0 output9/dt=1e30 output9/dcycle=0 output5/dt=0 output5/dcycle=0 job/final_restart=false time/tlim=1e30 time/ndiag=1"
arm() { local n=$1; shift; local D=$W/$n; mkdir -p $D; st "$n start: $*"
 OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 30 -J fs_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $C/bin/athena_fv_fs01_ecdbbaf28 -r $L/runs/T9NF/rst/t9l62.00014.rst -i /resnick/scratch/jingze/c5l_1211/deck.athinput -d $D $OUT $KNF "$@" time/nlim=5018 < /dev/null > $D/log 2>&1
 st "$n rc=$? FATAL $(grep -ac 'FATAL ERROR' $D/log) $(grep -a '^elapsed=' $D/log | tail -1)"; cpu "python3 -I winflip2.py $D 5000 > winflip_$n.txt 2>&1"; st "$n flips: $(tail -2 winflip_$n.txt | tr '\n' ' ')"; }
FS="rad_vet/face_surface=true rad_vet/face_donor_both=true"
arm A2p $FS rad_vet/dbg_fsarm=0; arm A4 $FS rad_vet/dbg_fsarm=2; arm A5 $FS rad_vet/dbg_fsarm=1
cpu "for f in t9l62.user.hst t9l62.hydro.hst; do cmp $W/A2p/\$f /resnick/scratch/jingze/patch114_1212/A2/\$f && echo \"\$f BITWISE A2p vs A2\"; done; python3 -I - <<'P'
import glob,re,sys,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
a={cy(p):p for p in glob.glob('$W/A2p/bin/*.vet_e.*.bin')}; b={cy(p):p for p in glob.glob('/resnick/scratch/jingze/patch114_1212/A2/bin/*.vet_e.*.bin')}
n=sum(np.array_equal(vett.read_bin(a[c])['vet_e'],vett.read_bin(b[c])['vet_e']) for c in sorted(set(a)&set(b))); print('vet_e A2p vs A2 bitwise', n, 'of', len(set(a)&set(b)))
P
" > $W/a2p_vs_a2.txt 2>&1; st "A2' vs A2: $(tr '\n' ' ' < $W/a2p_vs_a2.txt)"
st "RUN51 COMPLETE"
