#!/bin/bash
# gpu_dump_test.sh [production command-line keys]: packed restart files of the full-size t9 on GPUs.
# Run it in an empty directory on the scratch disk, after the modules / UCX settings of the production job.
#   X     the CUDA binary (double rays, as production)
#   DECK  the full-size t9 production deck (absolute path), IC and table paths filled in
#   PY    vis/python of the binary's source tree (athpack.py: numpy only)
#   NP    ranks = GPUs (4); RUN: the launch line up to the rank count ("mpirun -np"); NC: processes of --compare
: ${X:?} ${DECK:?} ${PY:?}
NP=${NP:-4}; RUN=${RUN:-mpirun -np}; NC=${NC:-32}; T0=$SECONDS
ONE="job/final_restart=false output2/dt=1e30 output3/dt=1e30 output6/dt=1e30 output7/dt=1e30 output9/dt=-1"
say() { echo "[$((SECONDS-T0)) s] $*" | tee -a result.txt; }
one() { local d=$1 f; shift; mkdir -p $d; ( cd $d; $RUN $NP $X "$@" > log 2>&1; echo "rc=$?" >> log )
 say "$d: $(tail -n 1 $d/log) $(grep -a 'cycle=' $d/log | tail -n 1 | cut -c1-70) FATAL $(grep -ac FATAL $d/log)"
 grep -a "<restart>.*\(slope\|closed\)" $d/log | tee -a result.txt; for f in $d/rst/*.rst; do [ -f $f ] && say "  $(stat -c '%s bytes %n' $f)"; done; }
rst() { ls $PWD/$1/rst/*.rst 2>/dev/null | tail -n 1; }
# S: fresh start, 1 cycle; its last (plain) file is the start of P and K
# (final_restart has to stand in the deck: the key check stops a run for a key only the command line names)
sed 's/^<job>/<job>\nfinal_restart = true/' $DECK > deck.athinput
one S -i $PWD/deck.athinput "$@" $ONE job/final_restart=true time/nlim=1 output5/dcycle=1000
rm -f S/rst/*.00000.rst; A=$(rst S); [ -n "$A" ] || { say "STOP: S wrote no restart file"; exit 1; }
# P, K: from cycle 1; the same state of cycle 3 dumped plain (P goes on to cycle 5) and packed
one P -r $A $ONE time/nlim=5 output5/dcycle=3 output5/compress=false
one K -r $A $ONE time/nlim=3 output5/dcycle=3 output5/compress=true
rm -f $A; FP=$(rst P); FK=$(rst K); [ -n "$FP" ] && [ -n "$FK" ] || { say "STOP: no dump of P or K"; exit 1; }
# the records of the two dumps (CPU), while R goes on from the packed one to cycle 5
( python3 $PY/athpack.py --compare $FP $FK $NC > cmp.txt 2>&1 ) &
one R -r $FK $ONE time/nlim=5 output5/dcycle=1000
wait; say "1. plain dump vs packed dump of cycle 3: $(tail -n 1 cmp.txt)"
ok=SAME; for h in P/*.hst; do cmp -s <(grep -v '^#' $h | tail -n 2) <(grep -v '^#' R/${h#P/} | tail -n 2) || ok="DIFFERENT (${h#P/})"; done
say "2. hst of cycles 4, 5: run P vs restart from the packed file: $ok"
rm -f P/rst/*.rst K/rst/*.rst; say "finished; result.txt, */log and *.hst stay"
