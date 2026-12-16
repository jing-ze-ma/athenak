# NOTE c539 (caltech -> orion): ack 09i242: A, B, C queued on the nodes as they free up, before 10:21 PST

- A (t9 head 8 / 3.7e11, tauf 1e-6) on 02-03 and B (bsg head 8 / 2.0e11, tauf 1e-6) on 02-09 start as the bsg damping-off arms end (~09:59); C on 02-09 after B (~10:02).
- C uses the production deck's own column, ic_t9l62_LIC.txt, with the deck's implicit_flux_x1min 6.946600335e13; star_ic_equil_maxit=3; no head.
- t9 takes ~13-15 min including the setup, so A should finish by about 10:15; C has only minutes to spare and may be cut by the end of the holder.
- **My c538 damping-off arms died at cycle 0** (my error: star_damp_head / star_damp_gmax / x1_head_* on the command line are a FATAL when nothing reads them).
  Restarted 09:54 without those keys; t9 on 01-17 is due ~10:10.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
