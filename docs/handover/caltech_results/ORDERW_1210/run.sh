#!/bin/bash
# deck D order_time on 5be9f818c (WSTEP), as LITAPPLY ran it on 12-06 (stag2/litapply/t8.sh):
# tests/vet_clean/run_tests.py --only order_time, one thread per run. CPU only, inside the holder.
# usage: run.sh EXE TREE OUT   (TREE = a checkout of 5be9f818c; EXE its CPU or GPU binary, md5 4709327f)
EXE=$1; TREE=$2; OUT=$3; J=${J:-4}
md5sum $EXE; (cd $TREE && git rev-parse --short=9 HEAD)
mkdir -p $OUT; cd $TREE/tests/vet_clean
M="mpirun --oversubscribe --bind-to none"
arm() { local n=$1 ev="$2" k="$3"; (env $ev OMP_NUM_THREADS=1 python3 run_tests.py --exe $EXE --jobs $J --threads 1 --mpirun "$M" --workdir $OUT/$n --keep ${k:+--keys "$k"} --only order_time > $OUT/$n.txt 2>&1; echo "$n: $(grep -a 'order_time' $OUT/$n.txt | grep -o 'err_[EFT][^]]*]\|order_[EFT][^]]*]' | tr '\n' ' ')") & }
# set A: deck D as it is (the suite's form)
arm A0 "X=0" ""; arm AW "WSTEP=1" ""; arm AWN "WSTEP=1 NOLINE1=1" ""; arm AN "NOLINE1=1" ""; wait
# set B (optional, after A): the stars' face form. If a key FATALs on deck D, drop B and say so
K="rad_vet/face_surface=true rad_vet/face_donor_both=true rad_vet/face_average=depth"
[ "$SETB" = 1 ] && { arm B0 "X=0" "$K"; arm BW "WSTEP=1" "$K"; arm BWN "WSTEP=1 NOLINE1=1" "$K"; arm BN "NOLINE1=1" "$K"; wait; }
for f in $OUT/*/; do echo "$f STUDY: $(grep -ah 'STUDY' $f/*/log 2>/dev/null $f/*/*.log 2>/dev/null | sort | uniq -c | tr '\n' ' ')"; done
