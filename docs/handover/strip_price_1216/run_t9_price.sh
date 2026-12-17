#!/bin/bash
# run_t9_price.sh STRIP_EXE BASE_EXE IC_FILE TABLE_DIR OUT_DIR : the t9 block's price of the strips on ONE GPU (see README.md)
set -u; H=$(cd $(dirname $0); pwd); X=$(realpath $1); B=$(realpath $2); IC=$(realpath $3); TB=$(realpath $4); mkdir -p $5; O=$(realpath $5); export OMP_NUM_THREADS=1
[ -f $O/kt.so ] || gcc -shared -fPIC -O1 -o $O/kt.so $H/kt.c
for d in s_t9 s_t9s; do sed "s#IC_FILE#$IC#; s#TABLES/\(ros\|pl\)#$TB/\1#" $H/$d.in > $O/$d.in; done
K="mesh/nx2=128 mesh/nx3=128 mesh/x2min=1.178097245096172 mesh/x2max=1.963495408493621 mesh/x3max=0.7853981633974483 rad_vet/verbose=1 time/ndiag=1"
for o in 2 3 4 5 6 7 9; do K="$K output$o/dt=1e30"; done
run() { n=$1; e=$2; d=$3; shift 3; rm -rf $O/$n; mkdir -p $O/$n; ( cd $O/$n; nvidia-smi --query-compute-apps=used_memory --format=csv,noheader,nounits -lms 200 > mem.txt & P=$!; $e -i $O/$d.in $K "$@" > log 2>&1 < /dev/null; rc=$?; kill $P; rm -rf bin rst
 python3 - $n $rc <<'P'
import re,sys
s=open('log',errors='replace').read(); t=[float(x) for x in re.findall(r'elapsed=(\S+) cycle=\d+',s)]; d=sorted(b-a for a,b in zip(t[3:],t[4:])) or [0]
m=[int(l) for l in open('mem.txt') if l.strip().isdigit()]; print('##',sys.argv[1],'rc',sys.argv[2],'steps',len(t)-1,'median s/step %.4f'%d[len(d)//2],'peak MiB',max(m or [0]),'warnings',s.count('CLEAN WARNING'),'FATAL',s.count('FATAL'))
P
 ); }
# (1) kernel timer: start + 1 step and 9 steps; the difference is 8 steps
export KOKKOS_TOOLS_LIBS=$O/kt.so
run sp_base_1 $B s_t9 time/nlim=1;   run sp_base_9 $B s_t9 time/nlim=9
run sp_strip_1 $X s_t9s time/nlim=1; run sp_strip_9 $X s_t9s time/nlim=9
run sp_one_9 $X s_t9s time/nlim=9 rad_vet/ray_strip_one=true
python3 $H/span.py $O
# (2) s per step, without the timer
unset KOKKOS_TOOLS_LIBS
run pl_base $B s_t9 time/nlim=20; run pl_strip $X s_t9s time/nlim=20; run pl_one $X s_t9s time/nlim=20 rad_vet/ray_strip_one=true
