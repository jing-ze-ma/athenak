#!/bin/bash
# mk.sh SET "nc npsi nt flags deg" [pattern]
T=/resnick/scratch/jingze/l3_1220/trk/acc; for f in $(ls $T/in | grep -E "${3:-.}"); do echo "$T/in/$f $T/out/$1_$f $2"; done > $T/$1.lst
