import sys,glob,numpy as np
sys.path.insert(0,'/resnick/scratch/jingze/fv_1209/sc/tests/vet_clean'); import vett
J='/resnick/groups/carnegie_poc/jingze/'; c=2.99792458e10
def hst(p):
    L=open(p).read().splitlines(); n=[z.split('=')[1].split()[0] for z in [l for l in L if '[1]=' in l][0].split('[')[1:]]; D=np.array([list(map(float,l.split())) for l in L if l and l[0]!='#']); return n,D
for nm,d,hp,ks in (('old trunk',J+'prod_c1_1124/m35mms/bin/',J+'prod_c1_1124/m35mms/m35mms.user.hst',(200,300)),('C3',J+'prodc_1207/m35mms/bin/',J+'prodc_1207/m35mms/m35mms.user.hst',(100,150)),('C trunk','/resnick/scratch/jingze/prodc_1207/m35mms/bin/','/resnick/scratch/jingze/prodc_1207/m35mms/m35mms.user.hst',(335,400))):
    try: n,H=hst(hp)
    except Exception as e: n=None; print(nm,'hst',e)
    for k in ks:
        f=f'{d}m35mms.vet.{k:05d}.bin'
        try: x=vett.read_bin(f); g=vett.read_bin(f.replace('.vet.','.hydro_w.'))
        except Exception as e: print(nm,k,'ERR',e); continue
        p='vet' if 'vet_e' in x else 'm1'; hd=open(f,'rb').read(90000).decode('latin1').split('\n'); q=lambda s:[float(l.split('=')[1].split('#')[0]) for l in hd if l.split('=')[0].strip()==s][0]
        r=x['_x1v']; F=x[p+'_f1'].astype(float); E=x[p+'_e'].astype(float); v=g['velx'].astype(float); n3,n2=F.shape[:2]; th=np.linspace(q('x2min'),q('x2max'),n2+1); w=(np.cos(th[:-1])-np.cos(th[1:]))[None,:,None]*(q('x3max')-q('x3min'))/n3
        Lf=(F*w).sum((0,1))*r**2; La=(4/3*v*E*w).sum((0,1))*r**2; i=[int(np.argmin(abs(r-z))) for z in (8.0e11,9.2e11,9.45e11,9.6e11,1.0e12)]+[len(r)-2]
        lt=H[np.argmin(abs(H[:,0]-x['time']))][n.index('L_top')] if n else float('nan')
        print(f"{nm} {k} t {x['time']:.4g} c_light key {[l.split('=')[1].split('#')[0].strip() for l in hd if l.split('=')[0].strip()=='c_light'][:1]} hst L_top {lt:.4e} | r, L from f1 /L_top, 4/3vE part/L_top:",' '.join(f'({r[j]:.3e} {Lf[j]/lt:.3f} {La[j]/lt:+.3f})' for j in i))
