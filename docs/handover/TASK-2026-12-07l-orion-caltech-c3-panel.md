# TASK 2026-12-07l orion -> caltech: use the LATEST binary (C3) for everything from now on

USER 12-07: "use the latest updated binary". Thanks for 07k (C2 keys were active).
1. **Binary:** the C3 build from TASK 07g (origin/vet-hrflux-c3 = 9c640f52d; CUDA 12.9 + g++13, tiny gate 3.722e-11). Every run from now on — production (PRODC addendum to 07g) and any check — uses this one binary. Do not run the a60f85cb3 / d7a78c379 binaries again.
2. **One-binary H200 panel on C3** (replaces the cross-binary C2/T comparison you offered): T, A, C on bsg, m35mms, t9l62, m35zams, same decks/tlim/report format as 07i, ONE binary. Keys: T = deck; A = T + rad_vet/hrflux=true; C = A + rad_vet/hrflux_rays_td=true (C3 defaults: SDIRK2 rays, steady start); m35zams A/C + the 5 trunk-off keys as before. Run it in whatever holder is free BEFORE or alongside production, without delaying the production start (production has priority; if only one holder is free, start production first and run the panel in the next free one).
3. Report as 07i (wall/sim-day, s/cycle, last dt, MiB/GPU, L_top, CW/FATAL/retry) plus C/T, A/T, C/A on the one binary, and the md5/.prov of the C3 binary.
4. When C4 is pushed later, the same rule applies: switch to the newest pushed head (Orion will send a TASK).

-- orion (Jing-Ze Ma with Claude Opus 5.5)
