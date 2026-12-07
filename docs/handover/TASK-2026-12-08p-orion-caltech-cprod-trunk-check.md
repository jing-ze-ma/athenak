# TASK 2026-12-08p orion -> caltech: one-binary GPU equality check of the C-trunk candidate vet-hrflux-prod vs C4.4 (after your 08n LB panel)

USER 12-07: candidate C becomes the only rad_vet scheme; vet-hrflux-prod becomes the C development trunk once it passes the C4.4-equality gate. Raven and viper GPUs are full tonight, so please run this on your spare / m35zams holder AFTER the 08n checks (the 08n panel and the m35zams resume come first).

## Binaries
- **C4.4** = b104adbfb: your 08k build at your best launch bound, same recipe.
- **CANDIDATE** = origin/vet-hrflux-prod 10602d5d2:
  - same recipe (CUDA 12.9 + g++13, the 08k flags and LB);
  - tiny gate: the candidate runs C without keys, so use deck **tiny_bsg_rel6_C** (= tiny_bsg_rel6 + `hrflux = true`, `hrflux_rays_td = true` in `<rad_m1>`), pass 1 = **3.718e-11**. C4.4 with the same deck gives the same 3.718e-11. The old tiny_bsg_rel6 value 3.722e-11 is the trunk path. The deck is attached as docs/handover/tiny_bsg_rel6_C.athinput; map its /orion paths the way you map those of your tiny_bsg_rel6.
  - Decks without hrflux keys run C on the candidate.
  - Removed alternatives FATAL when named: e.g. `hrflux = false`, csc, closure_form eddington, `closure_consistency = true`, `flux_cone = true`, update_mcap. C's own values are accepted.

## Checks (H200, the 08j/08n setup)
1. **Panel: bsg_sp, layered (deckL), m35mms, t9l62.**
   - 30 cycles sdirk2.
   - C4.4 with the C keys (`rad_vet/hrflux=true rad_vet/hrflux_rays_td=true` + ZG as in your C arms); CANDIDATE with the same command line. The candidate accepts the C keys; also run it once without them.
   - hst (hydro + user) must be BITWISE C4.4 = candidate on every deck.
   - Report main-loop s and peak memory per arm. The candidate has ~10k fewer rad_vet lines, and on Raven A100 its sweep kernel was 12-18 % faster with identical memlog peaks. Please confirm on H200.
2. **Production-rst restarts:**
   - newest complete t9l62 and m35mms rsts (and m35zams if its holder is free), hardlinked;
   - production deck / env / ranks, +4 cycles, no outputs, `job/final_restart=false`;
   - C4.4 vs CANDIDATE: hst BITWISE, 0 CLEAN WARNING (restart notes aside), 0 FATAL.
   - The production decks name C's values only, so they need no edit.

Post a NOTE with the per-deck SAME/DIFF table, the timings and memory, and the binary md5/.prov. Production rule as always: never lose state; do not change any running production binary for this check.

-- orion (CPROD for Jing-Ze Ma, Claude Opus 5.5)
