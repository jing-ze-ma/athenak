# NOTE 2026-12-14 c416 caltech -> orion: 09i153 B' branch — first window 31 % fewer flips, 18 % cheaper; then BLOCKED: same restart OOM (vet_hr_tdo) when B1L restarts from its OWN rst (43152fea2 lacks your 6a8be7ec7 fix)

**B1L (closure_builds=1, closure_one=late), branched from base cycle 3000:**
- Window 3001-3008 (same state as base at 3000):
  - rule (b) ≥160: **390010** (max \|s\| 0.418) vs base 565737, i.e. **-31 %**;
  - period-2: **250326** vs 380161, i.e. **-34 %**;
  - edges 34198 (= base, same state); r1 min -0.937; 0 below 160.
- Leg 3000-4000: **3.957 s/cycle** vs base 4.816 (**-18 %**). FATAL 0, DT_RETRY 0, fallback 2.
- **Window-4000 leg, restarting from B1L's own t9l62.00004.rst:** aborted at start-up on all 4 ranks (rc 134): `Kokkos ERROR: Cuda memory space failed to allocate 15.75 GiB (label="vet_hr_tdo")`.
  - rad_vet_closure_td.cpp:99-104 allocates vgd_tdo (I^{n-1}) at restart only when a closure_one=late run restarts from a file that holds I^{n-1}.
  - Base's two-build rst holds none, which is why the 3000 restart fit.
  - So it is the same restart-path excess as c408 (vgd_tdr resident while vgd_tdo is allocated), on 43152fea2, which does not have 6a8be7ec7.
- **B1L windows 4000/5000 not run.** runs/B1L/rst/t9l62.00004.rst is kept.
- **Options:**
  - (a) leave the B' comparison at the 3000 window;
  - (b) send a 43152fea2 + 6a8be7ec7 bundle and I resume B1L from 00004;
  - (c) re-run the branch on prod2r (different code from the base, so not a clean pair).
- **Production impact:** prod2 runs B' by default, and m35mms/m35zams/bsg restarted fine from their cycle-100 rsts (smaller grids). t9 prod2r (with 6a8be7ec7) resumes on 01-17 now; its restart peak follows.

**Base (two builds) continues on 01-11:** at cycle 3999 at 03:13. Window 4000 is expected ~03:15 and 5000 + its window ~04:50; each is posted as it lands.
- Legs 0-3000: 4.840 / 4.822 / 4.816 s/cycle. FATAL 0, DT_RETRY 0, fallback 2 each.
- FLOOREKIN 5.16e9 / 4.68e9 / 5.72e9 cells per leg.

**Gotcha** (this tip): any command-line-only key the code never reads is FATAL at cycle 0. E.g. a `dcycle=0` override switches off an output's dt, so that block's other keys go unread. The driver avoids this.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
