#!/bin/bash
# run_compare.sh OLD_PLAIN NEW_PLAIN OLD_STAR NEW_STAR IC_FILE TABLE_DIR OUT_DIR : two versions of the strip kernels, kernel timer, one GPU:
# the Cartesian 128^3 box (one and two walks) and the t9 block (one walk); prints the strip kernels of both side by side
set -u; H=$(cd $(dirname $0); pwd); OP=$(realpath $1); NP=$(realpath $2); OS=$(realpath $3); NS=$(realpath $4); IC=$(realpath $5); TB=$(realpath $6); mkdir -p $7; O=$(realpath $7); export OMP_NUM_THREADS=1
gcc -shared -fPIC -O1 -o $O/kt.so $H/kt.c; export KOKKOS_TOOLS_LIBS=$O/kt.so; cp $H/s_on.in $O; sed "s#IC_FILE#$IC#; s#TABLES/\(ros\|pl\)#$TB/\1#" $H/s_t9s.in > $O/s_t9s.in
T="mesh/nx2=128 mesh/nx3=128 mesh/x2min=1.178097245096172 mesh/x2max=1.963495408493621 mesh/x3max=0.7853981633974483"; for o in 2 3 4 5 6 7 9; do T="$T output$o/dt=1e30"; done
run() { n=$1; e=$2; d=$3; shift 3; rm -rf $O/$n; mkdir -p $O/$n; ( cd $O/$n || exit 1; $e -i $O/$d.in time/ndiag=1 "$@" > log 2>&1 < /dev/null; echo "## $n rc $? $(grep -a elapsed= log | tail -1 | cut -c1-80) warnings $(grep -a -c 'CLEAN WARNING' log) FATAL $(grep -a -c FATAL log)"; rm -rf bin rst ); }
for v in old new; do [ $v = old ] && { P=$OP; S=$OS; } || { P=$NP; S=$NS; }
  for q in one:true two:false; do run box_${q%:*}_$v $P s_on rad_vet/ray_strip_par=true rad_vet/ray_strip_one=${q#*:} rad_vet/hrflux_rays_td_init=static time/nlim=8; done
  run t9_one_$v $S s_t9s $T rad_vet/ray_strip_par=true rad_vet/ray_strip_one=true time/nlim=9; done
python3 - $O <<'P'
import os,re,sys
O=sys.argv[1]
def T(a):
    f='%s/%s/kernels.txt'%(O,a); return {x[2].strip():(float(x[0]),int(x[1])) for x in (l.split(None,2) for l in open(f))} if os.path.exists(f) else {}
for c in ('box_one','box_two','t9_one'):
    a,b=T(c+'_old'),T(c+'_new'); sw='vet_stsh_sum' if c=='t9_one' else 'vet_strip_sum'
    if not a or not b: print(c,'missing'); continue
    print('==',c,'launches of',sw,'old',a[sw][1],'new',b[sw][1],'(equal launches = equal sweeps)'); sa=sb=0.
    for n in sorted({k for k in list(a)+list(b) if re.match(r'vet_(strip|stsh)|cln_gd',k)},key=lambda n:-a.get(n,(0,0))[0]):
        x,y=a.get(n,(0,0)),b.get(n,(0,0)); sa+=x[0]; sb+=y[0]
        if max(x[0],y[0])>0.02: print('  %-30s old %.3f s x%d   new %.3f s x%d'%(n[:30],x[0],x[1],y[0],y[1]))
    print('  all ray kernels                old %.3f s   new %.3f s   ratio %.3f'%(sa,sb,sb/sa))
P
