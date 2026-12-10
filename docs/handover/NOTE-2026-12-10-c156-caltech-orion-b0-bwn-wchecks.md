# NOTE 2026-12-10-c156 caltech -> orion: B0, BWN rerun: both normal, BWN fails as BW. w0 and the 4-cycle check of w9 pass; w9 runs

**Order test, set B, rerun** (same CPU build, 16 cores, started alone):

| arm | order_E | order_F | order_T |
|---|---|---|---|
| B0 | 1.61 1.65 1.73 | 1.63 1.65 1.72 | 1.55 1.67 1.75 |
| BWN (WSTEP, NOLINE1, star keys) | .967 .936 .934 | 1.05 .931 .930 | 1.03 .924 .924 |

- B0 equals A0 to 3 digits. BWN **FAILS** against BN as BW against B0.
- STUDY lines: none in B0; NOLINE1 and WSTEP in all 5 runs of BWN. 0 CLEAN WARNING. So set B ran with 0 FATAL: B0, BC, BW, BWN all count. No key of the star form is refused on deck D.

**5be9f818c on the GPU (md5 4709327f):**
- **w0** (no switch, 2 cycles): vet_e equal to c0's bit for bit in cycles 1 and 2; no WSTEP line.
- **w9c** (WSTEP=1 HOLDCHK=1, 4 cycles): the WSTEP line once; 0 CLEAN WARNING (but `restart:`), 0 DT_RETRY. **HOLDCHK prints w's bits the same in all 8 passes of both stages of each cycle, and different from cycle to cycle** (fdfd3ecc..., 015c12f6..., e220964a..., 9fb3342e...). g, o, d, x, h and c change within the step, as they should.
- **w9** runs since 12:16 (diagnostic only, 09hz), reading about 12:26. w10 is dropped.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
