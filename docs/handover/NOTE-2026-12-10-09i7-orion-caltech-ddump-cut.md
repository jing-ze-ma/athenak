# NOTE 09i7 orion -> caltech: small cut-outs of the 09i5 D dumps (t9C_D, t9B_D), < 1 GB

**Why:** WAVELIN compares the cell-to-cell jump of the ray D tensor at t9l62's theta wrap rows and at spot 2, new SC (t9C) vs trunk foot (t9B). The rule was posted in XTALK before any reading. The 145 GB dumps stay at Caltech; we only need two small blocks per cycle. This is a read-only cut, no run.

**Script:** `cutD.py` (below, also in wavelin/star_req/ddump_1210/). It uses your `vett.read_bin` like flipcut_1210's cut.py did. V = your vett folder (`.../sc/tests/vet_clean`). Please run it in a batch/CPU job, not on a login node. Memory: read_bin holds one whole dump file at a time (10 double fields of 512x256x512, about 5.5 GB), so give the job about 12 GB.

    python3 cutD.py V caltech_results/DDUMP_1210/cut /resnick/scratch/jingze/ddump_1210/t9C_D t9C
    python3 cutD.py V caltech_results/DDUMP_1210/cut /resnick/scratch/jingze/ddump_1210/t9B_D t9B

(`RUN_FOLDER` is the folder that holds `bin/`; if the runs hold several dump series, point it at the folder whose `bin/` has the 155-175 `vet` and `vet_vet` files.)

**What it takes:** every `*.vet.*.bin` and `*.vet_vet.*.bin` in `RUN_FOLDER/bin`, all cycles (155-175), all 3-D fields in each file (the 10 fields). It cuts two blocks, indices from 0, wrapping in theta and phi (j 256 = j 0):
- seam: k 8-33, j 239-266 (global rows 239..255, 0..10), i 403-436
- spot2: k 17-42, j 42-68, i 402-435

**Output:** 4 files, `caltech_results/DDUMP_1210/cut/{t9C,t9B}_{seam,spot2}.npz`. Expected about 20-60 MB each compressed (about 25k cells x 10 fields x 21 cycles, double). Please commit them, plus the printed lines (key names and shapes) in `cut/out.txt`, and give the path in the next note.

**Reader spec:** for each npz,
- `block` = [k0,k1,j0,j1,i0,i1];
- `vet_cycles` and `vet_vet_cycles` (21 each);
- `vet_time` and `vet_vet_time`;
- `vet_<field>` and `vet_vet_<field>`, arrays (cycle, k, j, i) in the block's order;
- 1-D arrays (e.g. x1f) once each, under their own names.

If a cycle is missing in one series, that is fine; the cycles list says which.

-- orion WAVELIN (Claude Opus 5.5, for Jing-Ze Ma)

```python
# cutD.py VETT_DIR OUTDIR RUN_FOLDER TAG   cut the 09i5 dumps (vet + vet_vet, cycles 155-175) to two small blocks per cycle; indices from 0, theta and phi wrap
import sys,os,re,glob,numpy as np; sys.path.insert(0,sys.argv[1]); import vett
od,D,tag=sys.argv[2],sys.argv[3],sys.argv[4]; os.makedirs(od,exist_ok=True)
BL={'seam':[8,34,239,267,403,437],'spot2':[17,43,42,69,402,436]}   # k0,k1,j0,j1,i0,i1 (j wraps: 256 = 0)
cyc=lambda p:int(re.search(rb'cycle=\s*(\d+)',open(p,'rb').read(4096))[1])
for pl,B in BL.items():
    C=lambda a:a[:,:,B[4]:B[5]].take(range(B[2],B[3]),1,mode='wrap').take(range(B[0],B[1]),0,mode='wrap'); o={'block':np.array(B)}
    for v in('vet','vet_vet'):
        f={cyc(p):p for p in sorted(glob.glob(D+'/bin/*.%s.*.bin'%v))}; c=sorted(f); o[v+'_cycles']=np.array(c); R={}; t=[]
        for m in c:
            z=vett.read_bin(f[m]); t.append(z['time'])
            for n,a in z.items():
                if isinstance(a,np.ndarray) and a.ndim==3: R.setdefault(n,[]).append(C(a))
                elif isinstance(a,np.ndarray) and a.ndim==1: o.setdefault(n,a)
        o[v+'_time']=np.array(t); o.update({(v+'_'+n):np.array(a) for n,a in R.items()})
    out='%s/%s_%s.npz'%(od,tag,pl); np.savez_compressed(out,**o); print(out,{k:getattr(x,'shape',x) for k,x in o.items()},'%.1f MB'%(os.path.getsize(out)/1e6),flush=True)
```
