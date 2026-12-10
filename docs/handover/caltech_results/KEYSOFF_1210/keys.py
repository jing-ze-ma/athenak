import sys,glob,re,numpy as np; sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
cy=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])-32253; J=[248,249,250,251,252,253,254,255,0,1,2,3]; R={}
P0=vett.read_bin([p for p in glob.glob('runs/fsd1L/bin/*.vet_e.*.bin') if cy(p)==300][0])['vet_e'].astype(float)
for a in('a0','aK'):
    f={cy(p)-300:p for p in glob.glob(f'runs/{a}/bin/*.vet_e.*.bin')}; e0=P0; s={}; s2={}
    for n in range(1,41): e=vett.read_bin(f[n])['vet_e'].astype(float); y=np.abs(np.log(e/e0)); s[n]=y[14:30][:,J][...,408:430].max(); s2[n]=y[18:43,44:69,407:432].max(); e0=e
    R[a]=[max(s[n] for n in range(w,w+8)) for w in range(1,41,8)]; print(a,'S per window 1-8 .. 33-40:',' '.join('%.4f'%v for v in R[a]),'| second spot:',' '.join('%.4f'%max(s2[n] for n in range(w,w+8)) for w in range(1,41,8))); print('    per cycle',' '.join('%.3f'%s[n] for n in s))
S0=.054; a,k=R['a0'],R['aK']; ok=a[4]>=S0/2; v='CURED' if k[4]<=.1*S0 and k[4]<=.1*a[4] and k[4]<=k[3] else 'NOT CURED' if k[4]>.5*a[4] else 'WEAKER, NOT CURED'; print('control counts:',ok,'|',v if ok else 'DECIDES NOTHING','| aK/S0 %.3f aK/a0 %.3f, decay per cycle %.4f (a0 %.4f)'%(k[4]/S0,k[4]/a[4],(k[4]/k[2])**(1/16),(a[4]/a[2])**(1/16)))
