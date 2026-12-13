#!/bin/bash
# orion 09i113: T9NF half-dt arm (time/cfl_number 0.3 -> 0.15) from rst 00014 (cycle 5000), 36 cycles (= Part B's 18 at full dt), vet_e every cycle, hydro_w + vet every 2nd cycle; cutx (same 200 cells: fc_T9NF.txt), winflip2; dumps deleted after
W=/resnick/scratch/jingze/flip112_1212 L=/resnick/scratch/jingze/long_1212 C=/resnick/scratch/jingze/cand4_1209 H=9857379 N=hpc-sm-01-15 V=/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean
st() { echo "$(date '+%F %T') $*" >> $W/status; }
until grep -q "RUN46 COMPLETE" $W/status; do sleep 60; done
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
D=$W/halfdt_T9NF; mkdir -p $D; st "HALF start (cfl 0.15) from $L/runs/T9NF/rst/t9l62.00014.rst"
OUT="output2/dt=0 output2/dcycle=2 output2/bin_double=true output3/dt=0 output3/dcycle=2 output3/bin_double=true output6/variable=vet_e output6/id=vet_e output6/dt=0 output6/dcycle=1 output6/bin_double=true output7/dt=1e30 output7/dcycle=0 output9/dt=1e30 output9/dcycle=0 output5/dt=0 output5/dcycle=0 job/final_restart=false time/tlim=1e30 time/ndiag=1 time/nlim=5036 time/cfl_number=0.15"
OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 40 -J half113 env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $C/bin/athena_fv_ci92_fe7ac067b -r $L/runs/T9NF/rst/t9l62.00014.rst -i /resnick/scratch/jingze/c5l_1211/deck.athinput -d $D $OUT rad_vet/face_surface=false rad_vet/face_donor_both=false rad_vet/verbose=1 rad_vet/cone_residual=false < /dev/null > $D/log 2>&1
st "HALF rc=$? FATAL $(grep -ac 'FATAL ERROR' $D/log) $(grep -a '^elapsed=' $D/log | tail -1) dt: $(grep -a '^elapsed=' $D/log | awk '{print $4}' | sed -n '1p;2p;10p;36p' | tr '\n' ' ')"
srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=200G --gres=none -t 90 bash -c "cd $W; export PYTHONDONTWRITEBYTECODE=1; python3 -u winflip2.py $D 5000 > winflip_half.txt 2>&1; python3 -u cutx.py $V fc_T9NF.txt cut_T9NF_half.npz $D 200 > cutx_T9NF_half.txt 2>&1"
st "HALF winflip: $(tail -1 winflip_half.txt); cut $(ls -la $W/cut_T9NF_half.npz 2>/dev/null | awk '{print $5}') B"
rm -rf $D/bin; st "HALF dumps deleted"; st "RUN47 COMPLETE"
