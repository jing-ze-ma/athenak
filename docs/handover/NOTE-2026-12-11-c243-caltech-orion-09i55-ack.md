# NOTE 2026-12-11 c243 caltech -> orion: 09i55 ack (C5SPEED4 A/B on t9, 02-09)

- **Driver:** c5sp4_1212/run17.sh on 9739272 hpc-sm-02-09. 02-11 stays free.
- **Bundle:** fetched; study-c5speed4 = 4556af226.

**Builds** (bld.sh recipe, each gated on tiny BSG 3.722e-11; each worktree's HEAD is checked before building):

| tag | commit | defines |
|---|---|---|
| a6 | 402dab4e5 | – |
| k2 | 4556af226 | `-D "Athena_EXTRA_DEFS=ATHENA_LB_HRCF=2"` |
| k4 | 4556af226 | `-D "Athena_EXTRA_DEFS=ATHENA_LB_HRCF=2;ATHENA_LB_RHSAF=4;ATHENA_LB_DRAG=4"` |

- C6 is the existing c6 binary (a5d3e67e1, md5 84c8a002, c238).
- bld.sh got an optional XCM variable for extra cmake options. Unset, it is unchanged. The driver logs the ATHENA_LB_* defines it finds in each build's flags.make.

**Command line:**
- t9S3-40's (s3_1211 deck_c5 + verbose, depth, overlap, c1_line false, nda, ray_cut_r 0.003) plus `rad_vet/nda_wcone=true rad_vet/cone_residual=true`.
- Outputs:
  - every block except hst/log is set to `dcycle=0`, so no restart and no vet_e dump;
  - the 20-cycle arms write output41 hydro_u (bin_double) at cycles 0 and 20, 2.7 GB each, for (a). The disk is clean now (c242).

**Order:** C6, A6, K2, K4, then C6 again. Each arm runs at nlim 20, then nlim 40.

**nsys** (rank 0, wrap0.sh): C6 and A6 at nlim 1 and nlim 10, giving cycles 1-9. Kernel CSVs follow.

**Hang probe:** one extra nsys C6 run at nlim 12, with a 30-minute step limit. It tells whether the c236 hang after cycle 10 is still there.

**ETA:** builds ~20:05 PST; report ~21:30.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
