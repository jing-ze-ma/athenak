# 09ex: rule 2 over time. ring-mean (over phi) of F'_phi and line-mean (over theta) of F'_theta, rms over rings/lines; F' = F - 4/3 v E
import sys,glob,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
W='/resnick/scratch/jingze/cand4_1209/runs/'; sh=range(244,252); rms=lambda q:np.sqrt((q*q).mean())
for a in('lz_star','lzp_star','lz_ring','lzp_ring','P_m'):
    H=sorted(glob.glob(W+a+'/bin/*hydro_w*.bin')); V=sorted(glob.glob(W+a+'/bin/*.vet.*.bin')); k=1 if a.startswith('lzp') else 9
    for h_,v_ in list(zip(H,V))[-k:]:
        h,v=vett.read_bin(h_),vett.read_bin(v_); assert h['cycle']==v['cycle']; r=[]; A=[]; B=[]; C=[]
        for i in sh:
            E=v['vet_e'][...,i].astype(float); ap,at=4/3*E*h['velz'][...,i],4/3*E*h['vely'][...,i]; fp,ft=v['vet_f3'][...,i]-ap,v['vet_f2'][...,i]-at; p,t=rms(fp.mean(0)),rms(ft.mean(1)); r.append(p/t); A.append(p); B.append(rms(ap.mean(0))); C.append(t)
        print(a,h['cycle'],'t %.4e'%h['time'],'phi/theta',' '.join('%.2f'%q for q in r),'| theta/phi',' '.join('%.2f'%(1/q) for q in r),'| ringmean F_phi',' '.join('%.2e'%q for q in A),'| ringmean 4/3vE',' '.join('%.2e'%q for q in B),'| linemean F_th',' '.join('%.2e'%q for q in C),flush=True)
