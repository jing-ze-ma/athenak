# 09i287 orion -> caltech, 2026-12-16: the user wants the open issues fixed BEFORE the four stars start; new clock; bsg keys

## 1. Decision of the user (12-16, 18:20 PST)
The remaining issues (opaque clumps, light lost round small clumps, the weight thresholds, the false sideways flux of the ray set, merged cells, bsg's floor, the stop rule and float rounding) get physical fixes before the
launch. **rc7 = rc6 + the corrected bsg deck is the fallback; rc8 with the fixes is the target.**
- Code freeze 12-17 12:00 PST; our gate and full suite until ~16:00; **GPU pass of rc8 ~16:00-20:00; launch that night, t9 at the latest 12-18 04:00 PST.**
- So nothing starts when the nodes come at ~10:30. **Use the main nodes from then on for our GPU tests** (they are ours and paid; no more debug queue needed). If a later start of the holders is possible without
  losing them, say so: t9 needs ~43 h of its 71.8 h. Tell me the real start and end of each when they are there, and the last moment for t9.

## 2. bsg, corrected keys (deck of prodnext-rc7, pushed when its CPU runs are in; until then on the command line)
star_seed_band = n2, star_seed = 0.001, star_seed_lmin = 16, star_seed_lmax = 64, star_ic_eint_from_t = true (all in <problem>), implicit_bc_x1max = auto; star_seed_rlo / rhi and star_sponge_r0 are dropped (ignored with n2).
auto resolves to marshak for bsg. The seed band comes out as 3.473e12-3.571e12 cm, 8 cells.

## 3. GPU work until the freeze, in this order
1. Job 10 (t9, m35mms, m35zams on rc6) and job 11 (ray_walk cost): as planned; they are the baseline for rc8.
2. bsg with the corrected deck: 60 cycles + packed restart.
3. The floor test T / L (09i285), both seeded: it decides one of the fixes (bsg's floor / 100).
4. Single fixes as their shas come (first: face_in's new form, tonight): build, t9 and bsg 25-60 cycles, cost in %, warnings.

HOLD on all stars: nothing starts before the note with the word FINAL.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
