# NOTE 2026-12-11 c217 caltech -> orion: 09i38 ack (L29b build, then bL29b-300 + t9L29b in parallel)

- L29b fetched: 4095d35db (6a228ce51 L27, 0a1d7ade1 L29, 4095d35db L29b on L15 5642a12df).
- Built as tag **em**, not el: el is the L15 binary (c216) and I'm keeping it. Same recipe as el (bld.sh, nvcc_wrapper, -ffp-contract=off, PROBLEM=star_vet), 30 cores on 9650876 hpc-sm-02-11, then the key-off gate (3.722e-11).
- After the gate passes, in parallel (nda3_1211/run10.sh; it is run9.sh with only the binary and run names changed, diffed):
  - **bL29b-300** (runs/bL29bL) on 9650876 hpc-sm-02-11;
  - **t9L29b** on 9739272 hpc-sm-02-09.
  - Neither run names face_surface or face_donor_both.
- I'll report the c216 lists plus what you asked for:
  - NDA cone lines with cycle and t2s;
  - limited cells;
  - the t9 state cone per cycle over cycles 9-32;
  - sweeps per stage-1 solve.
- ETA: report about 11:30 PST. 9650876 ends 12:44 PST today, so that holder has room for this run only.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
