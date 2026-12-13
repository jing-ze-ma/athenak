#!/bin/bash
# orion 09i114: (A) A1 closure_c1_line=false, A2 face_surface+donor_both=true, from T9NF rst 00014 (cycle 5000), 18 cycles, vet_e every cycle only; winflip2. (A3 skipped: ci92 knows only closure_form=extrap1.)
# (B) cutpatch.py on rst 00014 + chain deck (CPU), then 18 cycles of the patch deck on 1 GPU with vet_e every cycle, winflip2
W=/resnick/scratch/jingze/patch114_1212 L=/resnick/scratch/jingze/long_1212 C=/resnick/scratch/jingze/cand4_1209 H=9857379 N=hpc-sm-01-15
R0=$L/runs/T9NF/rst/t9l62.00014.rst DK=/resnick/scratch/jingze/c5l_1211/deck.athinput B=$C/bin/athena_fv_ci92_fe7ac067b
st() { echo "$(date '+%F %T') $*" >> $W/status; }
cpu() { srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=300G --gres=none -t 120 bash -c "cd $W; export PYTHONDONTWRITEBYTECODE=1; $1"; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
KNF="rad_vet/face_surface=false rad_vet/face_donor_both=false rad_vet/verbose=1 rad_vet/cone_residual=false"
OUT="output2/dt=1e30 output2/dcycle=0 output3/dt=1e30 output3/dcycle=0 output6/variable=vet_e output6/id=vet_e output6/dt=0 output6/dcycle=1 output6/bin_double=true output7/dt=1e30 output7/dcycle=0 output9/dt=1e30 output9/dcycle=0 output5/dt=0 output5/dcycle=0 job/final_restart=false time/tlim=1e30 time/ndiag=1"
arm() { local n=$1; shift; local D=$W/$n; mkdir -p $D; st "$n start: $*"
 OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 30 -J p114_$n env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $B -r $R0 -i $DK -d $D $OUT $KNF "$@" time/nlim=5018 < /dev/null > $D/log 2>&1
 st "$n rc=$? FATAL $(grep -ac 'FATAL ERROR' $D/log) $(grep -a '^elapsed=' $D/log | tail -1)"
 cpu "python3 -u winflip2.py $D 5000 > winflip_$n.txt 2>&1"; st "$n flips: $(tail -1 winflip_$n.txt)"; }
arm A1 rad_vet/closure_c1_line=false
arm A2 rad_vet/face_surface=true rad_vet/face_donor_both=true
cpu "python3 -u cutpatch.py $R0 $DK $W/patch --j0 40 --nj 32 --k0 120 --nk 32 --name t9nf_p32 > cutpatch.txt 2>&1"; st "B cutpatch rc=$? $(tail -2 cutpatch.txt | tr '\n' ' ' | cut -c1-200)"
PD=$(ls $W/patch/*.athinput 2>/dev/null | head -1)
if [ -n "$PD" ]; then D=$W/P; mkdir -p $D; st "P start deck $PD"
 OUTP="$(grep -o '^<output[0-9]*>' $PD | tr -d '<>' | grep -vx 'output1\|output4' | sed 's/$/\/dcycle=0/' | tr '\n' ' ') job/final_restart=false time/ndiag=1"
 grep -q '^<output6>' $PD && OUTP="$OUTP output6/variable=vet_e output6/id=vet_e output6/dt=0 output6/dcycle=1 output6/bin_double=true"
 srun --overlap --jobid=$H -w $N -N1 -n1 -c7 --mem=200G --gres=gpu:nvidia_h200:1 --mpi=pmix -t 30 -J p114_P env OMP_NUM_THREADS=1 $B -i $PD -d $D $OUTP $KNF time/nlim=18 < /dev/null > $D/log 2>&1
 st "P rc=$? FATAL $(grep -ac 'FATAL ERROR' $D/log) $(grep -a '^elapsed=' $D/log | tail -1)"
 cpu "python3 -u winflip2.py $D 0 > winflip_P.txt 2>&1"; st "P flips: $(tail -1 winflip_P.txt)"; fi
st "RUN49 COMPLETE"
