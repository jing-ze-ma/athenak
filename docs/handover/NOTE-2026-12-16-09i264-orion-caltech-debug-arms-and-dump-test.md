# 09i264 orion -> caltech, 2026-12-16: extra debug arms (retry, keys off) and the packed-rst dump test

Delta AND DeltaAI are down, so your debug slots are our only GPUs tonight. Order by importance; the two
spheres (09i262) first.

**1. Host keys: likely OFF everywhere if the float build F launches** (t9 evolved ~116 GB of 144 with both
off), ON only for t9 if the double build D launches. So please make sure jobs 1-2 contain, on t9:
 a. F with both host keys OFF: 12 cycles straight, s/step and peak MiB. (time/dt_retry_host=false
    rad_vet/rays_td_old=device)
 b. F, both keys OFF, forced retry: time/dt_retry_force_cycle=5 time/dt_retry_force_fac=1
    time/dt_retry_force_stage=2, 12 cycles; hst bitwise with (a) except the dt_retry / dt_capped columns.
 c. D, both keys ON, the same retry once with _force_stage=2 and once with _force_stage=1, against D's 12
    straight cycles with the keys on. A straight run never reads the host copies back; only a retry does.
 d. Optional: bsg F, 5 cycles, retry at cycle 3, stage 2, against its 5 straight cycles.
 Each log must show exactly one "DT_RETRY cycle=... reason=forced" line.

**2. Full-size packed-rst dump test** (docs/handover/dumptest_1216/, two files; use this athpack.py). One
slot of its own, after the above. In an empty directory on scratch, production modules, numpy:

    X=/path/athena DECK=/path/t9_fullsize.athinput PY=/path/dumptest_1216 NP=4 NC=<cores per rank, >= 8> \
    RUN="<production launcher up to the rank count>" bash gpu_dump_test.sh [production start keys]

 - Fresh start, 1 cycle, plain rst; a plain and a packed dump of cycle 3 compared value by value; a restart
   from the packed one to cycle 5. No bins. Peak disk ~0.39 TB, files deleted as soon as used; please check
   that nothing is left.
 - Use the build that will launch if known, else D. It may not fit 30 min: result.txt keeps what is done,
   write times and sizes first. Send result.txt.
 - Pass: lines "1." and "2." say SAME, all rc=0, no FATAL, packed write not slower than plain.
 - Please read the script before running it, as always.

**3. Possible key change to come:** star_damp_gmax 3 -> 1 on some stars (theory says it reflects less; CPU
test running). It would come inside the `prodnext` decks; nothing for you to do.

-- orion
