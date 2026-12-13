#!/bin/bash
# orion 09i120 (b): BSGF deep patch. flipcells on window 30000 (W30000 start dumps + vet_e); reruns 18 cycles with hydro_w + vet every cycle from rst 00043 (cycle 30000) and 00036 (cycle 25000); cutx on the 30000 flip cells for both; repro vs original vet_e (30000 only; 25000 window's vet_e exists too); dumps deleted after. On 02-09 (free until 07:27).
W=/resnick/scratch/jingze/bsgpatch_1213 L=/resnick/scratch/jingze/long_1212 C=/resnick/scratch/jingze/cand4_1209 H=9739272 N=hpc-sm-02-09
TB=/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/bsg/rosseland_mesakap_gs98_x0.70_z0.008.txt V=/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean DK=/resnick/groups/carnegie_poc/jingze/prod_c1_1124/bsg/deck.athinput
st() { echo "$(date '+%F %T') $*" >> $W/status; }
cpu() { srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=200G --gres=none -t 120 bash -c "cd $W; export PYTHONDONTWRITEBYTECODE=1; $1"; }
cpu "python3 -u flipcells.py $TB $V $W/first_30000 fc30 BSGF=$L/runs/BSGF > print_30000.txt 2>&1"; st "A30000: $(grep -a '^== ' print_30000.txt | head -1 | cut -c1-200)"
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
KB="rad_vet/face_surface=true rad_vet/face_donor_both=true rad_vet/verbose=1 rad_vet/closure_consistency=false rad_vet/clean_stag_fwb=false rad_vet/clean_stag_fwb_ring=false"
for pr in 30000:00043 25000:00036; do w=${pr%%:*} r=${pr#*:}; D=$W/rerun_$w; mkdir -p $D
 OUT="output2/dt=0 output2/dcycle=1 output2/bin_double=true output3/dt=0 output3/dcycle=1 output3/bin_double=true output6/dt=1e30 output6/dcycle=0 output7/dt=1e30 output7/dcycle=0 output5/dt=0 output5/dcycle=0 job/final_restart=false time/tlim=1e30 time/ndiag=1 time/nlim=$((w+18))"
 st "rerun $w start from rst $r"
 OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 30 -J bp_$w env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $C/bin/athena_fv_ci92_fe7ac067b -r $L/runs/BSGF/rst/bsg3d.$r.rst -i $DK -d $D $OUT $KB < /dev/null > $D/log 2>&1
 st "rerun $w rc=$? FATAL $(grep -ac 'FATAL ERROR' $D/log) $(grep -a '^elapsed=' $D/log | tail -1) dumps $(ls $D/bin | wc -l)"
 cpu "python3 -u repro.py BSGF $D > repro_$w.txt 2>&1; python3 -u cutx.py $V fc30_BSGF.txt cut_$w.npz $D 425 > cutx_$w.txt 2>&1"; st "rerun $w repro: $(grep -c BITWISE repro_$w.txt) bitwise of $(grep -c cycle repro_$w.txt); cut $(ls -la $W/cut_$w.npz 2>/dev/null | awk '{print $5}') B"
 rm -rf $D/bin; st "rerun $w dumps deleted"; done
st "RUN55 COMPLETE"
