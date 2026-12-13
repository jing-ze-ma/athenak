#!/bin/bash
# orion 09i130 B3h: ci92 from BSGF rst 00043, 64 cycles, hydro_w + vet_e every cycle (box cut), + hydro_w/vet at 30064 for R_ph; 02-09
W=/resnick/scratch/jingze/box122_1213 L=/resnick/scratch/jingze/long_1212 C=/resnick/scratch/jingze/cand4_1209 H=9739272 N=hpc-sm-02-09
st() { echo "$(date '+%F %T') $*" >> $W/status; }
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
DK=/resnick/groups/carnegie_poc/jingze/prod_c1_1124/bsg/deck.athinput
KB="rad_vet/face_surface=true rad_vet/face_donor_both=true rad_vet/verbose=1 rad_vet/closure_consistency=false rad_vet/clean_stag_fwb=false rad_vet/clean_stag_fwb_ring=false"
OUT="output2/dt=0 output2/dcycle=1 output2/bin_double=true output3/dt=0 output3/dcycle=30064 output3/bin_double=true output6/variable=vet_e output6/id=vet_e output6/dt=0 output6/dcycle=1 output6/bin_double=true output7/dt=1e30 output7/dcycle=0 output5/dt=0 output5/dcycle=0 job/final_restart=false time/tlim=1e30 time/ndiag=1 time/nlim=30064"
D=$W/B3h; mkdir -p $D; st "B3h start"
OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 40 -J b130 env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $C/bin/athena_fv_ci92_fe7ac067b -r $L/runs/BSGF/rst/bsg3d.00043.rst -i $DK -d $D $OUT $KB < /dev/null > $D/log 2>&1
st "B3h rc=$? FATAL $(grep -ac 'FATAL ERROR' $D/log) $(grep -a '^elapsed=' $D/log | tail -1)"
srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=150G --gres=none -t 40 bash -c "cd $W; python3 -I boxh.py $D > boxh_B3h.out 2>&1; python3 -I /resnick/scratch/jingze/flip112_1212/winflip2.py $D 30000 > winflip_B3h.txt 2>&1"; st "B3h: $(cat $W/boxh_B3h.out) $(tail -1 $W/winflip_B3h.txt)"
mkdir -p $W/B3h_end; for f in $D/bin/*.hydro_w.*.bin $D/bin/*.vet.*.bin; do c=$(head -c 4096 $f | grep -ao 'cycle= *[0-9]*' | head -1 | grep -o '[0-9]*$'); [ "$c" = 30064 ] && mv $f $W/B3h_end/; done
rm -rf $D/bin; st "B3h dumps deleted (box + 30064 end dumps kept)"; st "RUN60 COMPLETE"
