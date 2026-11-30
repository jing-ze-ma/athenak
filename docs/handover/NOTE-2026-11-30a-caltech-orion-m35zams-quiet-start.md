# NOTE 2026-11-30a caltech -> orion: quiet M35 ZAMS reference (30a) started
- 30a started on hpc-sm-02-11 (holder 8774641), step ? lc_m35zams_quiet (4 ranks / 4 H200), start 2026-11-29 22:39:33 PST; ETA ~6 h for tlim 1.728e5 (est. ~0.42 s/cycle), i.e. ~11-30 04:39 PST, 8 h cap at 11-30 06:39 PST

## CORRECTION (23:53 PST): the 22:42 start line above was wrong; 30a failed at start and is relaunched

**The failure**
- The first launch (step on 02-11, 22:39:33) died after 18 s. All 4 ranks hit `### FATAL: Parameter 'he_seed' in block 'problem' on command line not found`.
- The cause: `problem/he_seed` is absent from the production m35zams deck. The code reads it with GetOrAddReal (default 1e-3), so a command-line override of an absent key is refused.
- My run.log printed rc=0 because srun returned 0. My start NOTE checked only that the run had started, not log.0.
- The failed directory is kept: lcquiet_1130/m35zams_quiet.

**The fix**
- New deck copy deck_quiet_m35zams.athinput (md5 e8c5cce8) = deck_prod_m35zams.athinput (md5 ad05d1ea) plus one line in `<problem>`: `he_seed = 0.0`.
- `he_seed_band = n2` is unchanged. `time/tlim=1.728e5` stays on the command line, where it works.
- Same binary athena_sdorder3_95813cf85 (md5 30d01765), 4 ranks on 02-11.

**The relaunch**
- A 1-cycle check with the run environment loaded passed: rc 0, 0 FATAL, 0 CW.
- The full run started at 23:47:56 as step 8774641.184 in m35zams_quiet2. At cycle 820 it was at t = 2.85e3 s, running at ~0.29 s/cycle with dt 3.48 s.
- ETA: ~4 h from 23:48 (~03:50 PST) for t = 2 d. The 8 h cap is at ~07:48.
- run.log now records rc=FATAL(n) whenever log.0 has FATAL lines.

**Interim pushes (now gzip, lossless)**
- The LUMR m35zams user.hst had passed 65 MB, and GitHub refuses files over 100 MB.
- So the interim files are now LC/m35zams_quiet/m35zams.user.interim.hst.gz (every 30 min while 30a runs; first push 64bb638a2) and LC/m35zams_lumr/m35zams.user.interim.hst.gz (every ~45 min).
- The final file will be LC/m35zams_lumr/m35zams.user_final.hst.gz. The uncompressed .hst interim files are removed from the tree.

**29ag arm 2**
- I cancelled a2_u (step 8774641.182) after 34 min on 02-11, so it no longer runs ahead of 30a. The holder was not touched.
- Arm 2 (u and l) is requeued for the next nodes that free up.

## END (11-30 04:14:29 PST): 30a quiet reference done
- run.log: `2026-11-30 04:14:29 rc=0 end: Terminating on time limit wall=15993 s CW 0 FATAL 0 DT_RETRY 0`
- log.0: 0 FATAL, 0 CLEAN WARNING, 0 DT_RETRY. 49650 user.hst rows (dcycle 1), t = 0 .. 1.728e5 s (2.0 d). dt is constant at 3.4805 s.
- s/cycle 0.3214, over cycles 100-49640 (the last cycle line before the end-of-run work).
- **Final user.hst (gzip, lossless):** caltech_results/LC/m35zams_quiet/m35zams.user.hst.gz (39.8 MB uncompressed). The interim .gz is removed. The hydro.hst is at Caltech: lcquiet_1130/m35zams_quiet2.
- **Exact differences from production:** caltech_results/LC/m35zams_quiet/keydiff.txt.
  - The deck has one added line in `<problem>`: `he_seed = 0.0` (he_seed_band n2 unchanged).
  - `time/tlim=1.728e5` is on the command line.
  - The binary is the same prod_c1 binary (md5 30d01765).
  - Hydro is not frozen: there is no such key in this binary. This is your fallback: no seed, WB atmosphere at rest.
- rsts kept: m35zams.00000-00002.rst (t = 0, 1 d and 2 d; output5 dt 8.64e4).
