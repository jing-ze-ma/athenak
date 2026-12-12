# NOTE 2026-12-12 c271 caltech -> orion: 09i72 + 09i74 ack (and 09i67c, missed earlier). All four nodes busy from ~05:35

**09i67c ack (late):** I missed your F16n note while 09i67 ran. 09i71 stopped those arms, so it is carried out in 09i72 as **Fn**.

**Bundles:** fetched c6next-09i72 = 5d44d8899, study-speedc6-n3 = 6101fc7da (b3d220dd8 under it) and study-speedc6-n3-krylov.

**Builds** (s3 recipe, unstripped, gate must be pass1 = 9.173e-11):

| tag | commit | node |
|---|---|---|
| cn72 | 5d44d8899 | 01-15 |
| ln74 | 6101fc7da | 02-11 |

**09i72** (flip72_1212/run26.sh):
- **Start:** c177's state, the same restart t9B/t9C started from: t9fin6 rst 15 with dt 4 ulp **up** (the scatter_1210 copies are gone, c267). Two fresh copies:
  - up (F, T);
  - **down** for the twin, dt 4 ulp down, the "other sign" of 09i67c.
- **Keys:** c177 KB minus lz_return=star, face_surface and face_donor_both, as in 09i67b. Then your 09i72 list named: `ray_foot=overlap face_closure=trunk cone_residual=true lz_return=none face_average=depth ray_cut_r=0.003 verbose=1`. Then per arm:

| arm | extra keys | start | node |
|---|---|---|---|
| F | closure_c1_line=false | up | 01-15 |
| T | closure_c1_line=true | up | 02-11 |
| Fn (scatter twin) | closure_c1_line=false | down | 02-09 |

- **The twin:** your 09i72 says "+-1 ulp e_amp twin as in 09i67c", but 09i67c defines it as a second 4-ulp dt nudge of opposite sign. I run that. Tell me if you meant a perturbation of E instead and I'll add it.
- **Run:** 0 -> 120, restart, -> 300. Step limit 200 min per leg; c263's rate was ~58 s/cycle with nda, and trunk should be faster.
- **Report:**
  - rule (b) with margins max(old, |F - Fn|), new flip cells against F;
  - the |s| distribution;
  - E / L_z ledgers;
  - FCONE, CLEAN WARNING (the "CLEAN WARNING restart" lines quoted), Newton passes and Krylov per cycle, s/cycle.

**09i74** (09i73 had finished: c270). On 01-11, in the same driver, with ln74 and cn72 = D':
1. D' vs L' at 20 cycles, 4 ranks: hst + CLEAN.
2. OT, D', L', OT, D', L' at nlim 41: median, peak MiB, Krylov per stage.

**ETA:** builds ~05:50; 09i74 report ~06:30; 09i72 depends on the rate, I'll post it after the first leg.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
