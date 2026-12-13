#!/bin/bash
# 09i112 Part B redo (c325: the first cut looked for fc_<run>.txt, flipcells names it fc_<run>_<run>.txt; links made): B only, after RUN47. Was: A) flipcells.py on window 5000 for T9NF + T9FSnc; B) rerun 18 cycles from rst 00014 (cycle 5000) with hydro_w + vet (double) every cycle, cutx.py (200 cells), reproduce check, delete dumps; T9NF then T9FSnc
W=/resnick/scratch/jingze/flip112_1212 L=/resnick/scratch/jingze/long_1212 C=/resnick/scratch/jingze/cand4_1209 H=9857379 N=hpc-sm-01-15
TB=/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt V=/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean
st() { echo "$(date '+%F %T') $*" >> $W/status; }
cpu() { srun --overlap --jobid=$H -w $N -N1 -n1 -c8 --mem=200G --gres=none -t 120 bash -c "cd $W; export PYTHONDONTWRITEBYTECODE=1; $1"; }
until grep -q "RUN47 COMPLETE" $W/status; do sleep 60; done
. /etc/profile.d/modules.sh; module purge >/dev/null 2>&1; module load gcc/13.2.0-gcc-11.3.1-limvwj2 cuda/12.9.0-none-none-pfmzfdv hpcx/2.17.1/hpcx-ompi >/dev/null 2>&1
DK=/resnick/scratch/jingze/c5l_1211/deck.athinput B=$C/bin/athena_fv_ci92_fe7ac067b
OUT="output2/dt=0 output2/dcycle=1 output2/bin_double=true output3/dt=0 output3/dcycle=1 output3/bin_double=true output6/dt=1e30 output6/dcycle=0 output7/dt=1e30 output7/dcycle=0 output9/dt=1e30 output9/dcycle=0 output5/dt=0 output5/dcycle=0 job/final_restart=false time/tlim=1e30 time/ndiag=1 time/nlim=5018"
declare -A K=([T9NF]="rad_vet/face_surface=false rad_vet/face_donor_both=false rad_vet/verbose=1 rad_vet/cone_residual=false" [T9FSnc]="rad_vet/face_surface=true rad_vet/face_donor_both=true rad_vet/verbose=1 rad_vet/cone_residual=false")
for r in T9NF T9FSnc; do D=$W/rerun2_$r; mkdir -p $D; st "B2 $r rerun start from $L/runs/$r/rst/t9l62.00014.rst"
 OMPI_MCA_io=romio321 srun --overlap --jobid=$H -w $N -N1 -n4 -c4 --mem=440G --gres=gpu:nvidia_h200:4 --mpi=pmix -t 30 -J r112b_$r env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 $B -r $L/runs/$r/rst/t9l62.00014.rst -i $DK -d $D $OUT ${K[$r]} < /dev/null > $D/log 2>&1
 st "B2 $r rerun rc=$? FATAL $(grep -ac 'FATAL ERROR' $D/log) $(grep -a '^elapsed=' $D/log | tail -1) dumps $(ls $D/bin | wc -l)"
 cpu "python3 -u repro.py $r $D > repro2_$r.txt 2>&1; python3 -u cutx.py $V fc_$r.txt cut_$r.npz $D 200 > cutx2_$r.txt 2>&1"; st "B2 $r repro: $(grep -c BITWISE repro2_$r.txt) bitwise of $(wc -l < repro2_$r.txt); cut: $(ls -la cut_$r.npz 2>/dev/null | awk '{print $5}') B"
 rm -rf $D/bin; st "B2 $r rerun dumps deleted"; done
st "RUN48 COMPLETE"
