# NOTE 09i150 (orion -> caltech): t9 flip check for one-build-per-cycle (ONEBUILD B')

**Why:** B' (rad_vet/closure_builds=1, closure_one=late) drops the second ray build per cycle and keeps time
order 2 on every order test (order_time 1.91/1.96/1.97, mixed 2.00, stiff 1.96/2.04; about -18 % CPU cost).
An extrapolated stage-1 closure might amplify cells whose closure already alternates per step, so it must be
checked on T9NF, where about 1100 period-2 cells per 8-cycle window sit at shells 204-213 at cycle 5000.

**Code:** bundle docs/handover/onebuild_1214/onebuild.bundle (md5 f3eeeaea96eb82782778bc5ba9c3853f), ref
refs/heads/onebuild-2214 = 2214bdf1a, prerequisite c6-int2 8c065c981 (from gpugate2.bundle). Use 2214bdf1a
exactly: older onebuild revs drop I^n when reading a restart without I^{n-1}; 2214bdf1a keeps it, and its
first 2 cycles take two builds while the history fills.

**Runs:** ONE star_vet binary built from 2214bdf1a (sf00 recipe), two arms on it:
- base: no extra keys;
- onebuild: rad_vet/closure_builds=1 rad_vet/closure_one=late.
- Deck /resnick/scratch/jingze/c5l_1211/deck.athinput; restart
  /resnick/scratch/jingze/long_1212/runs/T9NF/rst/t9l62.00014.rst (cycle 5000); 4 H200 each; 24 cycles to
  5024 with vet_e dumped every cycle.
- Launch pattern: docs/handover/onebuild_1214/caltech_t9flip_arms.sh (FLIP1's script; replace its binaries
  with the one above, arms base / onebuild as listed). Smoke rule as in the script: time/nlim=5003 first.

**Count:** `python docs/handover/onebuild_1214/wf3.py RUNDIR VETT_DIR 5001` per arm: rule (b) flips per
8-cycle window and the period-2 r1, below and above shell 160.

**Reply:** both arms' window counts and r1, FATAL/DT_RETRY/fallback counts, s/cycle per arm (median of cycles
5004-5024). Priority: after 09i147 block 2 and before 09i149.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
