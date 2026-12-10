import re,sys,glob,os,numpy as np
W='/resnick/scratch/jingze/scf_1209/runs/'; T={}
for a in sys.argv[1:]:
    L=open(W+a+'/log').read(); t={int(c):float(e) for e,c in re.findall(r'^elapsed=(\S+) cycle=(\d+)',L,re.M)}; c0=32253; k=sorted(t); hi=[c for c in k if c<32283][-1]; s=(t[hi]-t[c0+5])/(hi-c0-5); d=np.diff([t[c] for c in k if c0+5<=c<=hi]); T[a]=s
    g=lambda p:(re.findall(p,L) or ['-'])[-1]; I=[(int(c),int(x),int(y)) for c,x,y in re.findall(r'^CLEAN cycle (\d+) t2s \d it \d+ \(sum (\d+)\).*solves (\d+)',L,re.M)]; I=I or [(0,0,0)]
    sm={}
    for l in open(W+a+'/smi.txt'):
        q=l.split(',')
        if len(q)==2 and q[1].strip().isdigit(): sm[q[0]]=max(sm.get(q[0],0),int(q[1]))
    print(f'{a}: s/cycle {s:.3f} (cycles 6-{hi-c0}; median {np.median(d):.3f}, min {d.min():.3f}, max {d.max():.3f}) | sweeps rank 0 {g("sweeps ([0-9.]+) ")} s in {g("vet_gd: ([0-9]+) builds")} builds, halo+walls {g("halo.walls ([0-9.]+)")} MPI wait {g("MPI wait ([0-9.]+)")} | per stage: lin. iterations {np.mean([i[1] for i in I]):.1f} solves {np.mean([i[2] for i in I]):.2f} ({len(I)} stages) | device peak MiB {max(sm.values()) if sm else 0} | CW {L.count("CLEAN WARNING")} RETRY {len(re.findall("^DT_RETRY",L,re.M))}')
    for l in re.findall(r'^SCF.*$',L,re.M)[:4]: print('   ',l[:420])
b=[T[a] for a in('base_e051','t_a','t_b') if a in T]; r=np.mean([T[a] for a in('t_a','t_b') if a in T]); print('against the trunk arm(s):',{a:round(v/r,4) for a,v in T.items()})
