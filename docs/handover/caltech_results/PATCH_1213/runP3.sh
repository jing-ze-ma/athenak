#!/bin/bash
W=/resnick/scratch/jingze/patch114_1212 C=/resnick/scratch/jingze/cand4_1209 H=9857379 N=hpc-sm-01-15
st() { echo "$(date '+%F %T') $*" >> $W/status; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
D=$W/P3; rm -rf $D; mkdir -p $D; st "P3 start (patch deck minus seed keys and unused output blocks)"
srun --overlap --jobid=$H -w $N -N1 -n1 -c7 --mem=200G --gres=gpu:nvidia_h200:1 --mpi=pmix -t 30 -J p114_P3 env OMP_NUM_THREADS=1 $C/bin/athena_fv_ci92_fe7ac067b -i $W/patch2/t9nf_p32_run.athinput -d $D output6/variable=vet_e output6/id=vet_e output6/dt=0 output6/dcycle=1 output6/bin_double=true time/ndiag=1 rad_vet/face_surface=false rad_vet/face_donor_both=false rad_vet/verbose=1 rad_vet/cone_residual=false time/nlim=18 < /dev/null > $D/log 2>&1
st "P3 rc=$? FATAL $(grep -ac 'FATAL ERROR' $D/log) $(grep -a '^elapsed=' $D/log | tail -1)"
srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=100G --gres=none -t 30 bash -c "cd $W; python3 -I winflip2.py $D 0 > winflip_P3.txt 2>&1"; st "P3 flips: $(tail -2 winflip_P3.txt | tr '\n' ' ')"; st "RUNP3 COMPLETE"
