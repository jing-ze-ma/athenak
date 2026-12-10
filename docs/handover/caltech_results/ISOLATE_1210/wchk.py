import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
a=sys.argv[1]; L=open(f'runs/{a}/log').read(); cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-32553; g=lambda d:{cy(p):p for p in glob.glob(d+'/bin/*.vet_e.*.bin')}; cw=len([l for l in L.splitlines() if 'CLEAN WARNING' in l and 'restart:' not in l]); rt=len(re.findall('^DT_RETRY',L,re.M))
if a=='w0':
    A,B=g('runs/w0'),g('/resnick/scratch/jingze/onestate_1210/runs/c0'); d=[int((vett.read_bin(A[n])['vet_e']!=vett.read_bin(B[n])['vet_e']).sum()) for n in(1,2)]; print('w0 cells that differ from c0, cycles 1 2:',d,'WSTEP lines',L.count('STUDY WSTEP'),'W0 EQUAL' if d==[0,0] and 'STUDY WSTEP' not in L else 'W0 DIFFERS')
else:
    H=[l for l in L.splitlines() if 'HOLDCHK' in l]; print('HOLDCHK lines',len(H)); [print('  ',l[:220]) for l in H[:14]]; W={}
    for l in H:
        m=re.search(r'cycle (\d+)',l); w=re.search(r'\bw[ =:]+(\S+)',l)
        if m and w: W.setdefault(m[1],[]).append(w[1])
    print('w per cycle: distinct values',{c:(len(v),len(set(v)),v[0]) for c,v in W.items()}); one=bool(W) and all(len(set(v))==1 for v in W.values()) and len({v[0] for v in W.values()})==len(W); print('WSTEP lines',L.count('STUDY WSTEP'),'CW',cw,'RETRY',rt,'W9C HOLDS' if one and L.count('STUDY WSTEP')==1 and cw==0 and rt==0 else 'W9C NOT SHOWN')
