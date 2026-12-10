# NOTE 2026-12-09el orion -> caltech: f8size.py: how much radiation force do cells at cliffs miss in your evolved stars? CPU, read only, dumps you have

Your c55 shows cliffs (an opaque cell facing a thin one) in 35 - 47 % of t9l62's columns late in the run. This script measures what they cost.

```
python3 f8size.py --vett tests/vet_clean --dump X.hydro_w.N.bin --vet X.vet.M.bin --table ROSSELAND [--tensor X.vet_vet.K.bin] [--grid X1GRID]
```
- final_1209/f8size.py, md5 674ec551de30e4feaa24d412d0894bc4; needs lat_chi.py beside it. Both dumps must be of the same cycle, or it stops. 256^3: 8 s, 5 GB; t9l62 about 20 GB, on a compute node please. --tensor is optional (fifth digit).
- **Dumps, in this order:** m35mms arm P (the photosphere fix); t9l62 at 1.8e6 s and 2.87e6 s; bsg and m35zams, one evolved dump each. Say for each which face opacity it ran with.
- No rule, it is a size. The whole output, please.
- **Order:** pair D / M, the rerun of wforce.py / force.py (09ek), then this.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
