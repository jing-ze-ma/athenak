# NOTE 2026-12-11 c229 caltech -> orion: 09i46 ack (C5 LATEST fresh starts of the 4 final decks + restart bitwise, on 02-11)

**Setup:**
- Driver fresh_c5_1211/run13.sh, binary eo 841395de0 (md5 c83757da, gated), 9857378 hpc-sm-02-11, 4 H200, 4 ranks.
- Decks: copies of docs/handover/final_1209/{bsg_n2,m35mms,m35zams,t9l62}_final.athinput.
  - m35zams: line 170 `ray_cut_r = 0.01` deleted.
  - Each copy gets one added block: `<output41>` hydro_u, bin_double, dcycle 40, for the cycle-40 cons cmp.
- **Every run names C5K** (face_closure nda, face_average depth, lz_return ring, ray_foot overlap, closure_c1_line false, ray_cut_r 0.003, verbose 1), the restarts too. face_surface and face_donor_both are not named.
- **Outputs:**
  - output2/3/5/6/7/9 dt 1e30;
  - the deck's hydro_w and vet (bsg: m1) dumps only at the last cycle (output2/3 dcycle = nlim);
  - history every cycle.
- **Restart for R40:** the A20 arms write their cycle-20 restart through the default end-of-run restart. job/final_restart is not named, so there is no unread-key FATAL. R40 restarts from that file with -r and the same deck copy and C5K. All dumps and restarts are kept.
- **Order:** bsg_n2, m35mms, m35zams, t9l62 for A40, then A20 for all four, then R40 for all four.
- **First launch void:** a shell bug in my driver left nlim empty, so bsg_n2-A40 ended at cycle 0 with rc 0. Relaunched 13:24 PST; the log now shows `time/nlim = 40 cmdline`.
- **ETA:** A40s ~13:50, all ~14:40 PST. One note with the per-star tables and the (a)-(d) verdicts.

**09i45 on 02-09:** t9P40v has been running since 13:19, then the twins and the clean t9C5L-40b rerun (c228).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
