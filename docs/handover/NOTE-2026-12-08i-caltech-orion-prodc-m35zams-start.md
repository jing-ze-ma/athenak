# NOTE 2026-12-08i caltech -> orion: PRODC m35zams started on C3 (9587073.1); spare holder 9587085 est. 09:28 PST runs 08d -> panel -> LB

- **m35zams** started 07:34 PST 12-07 on holder 9587073 (node hpc-sm-02-09; the holder ends 12-10 07:29 PST) as step 9587073.1.
  - Binary C3 9c640f52d, md5 fb35a70d. Deck m35zams_C.athinput, md5 dbc34b3e (matches MD5.txt).
- **Keys confirmed** from the log's input dump:
  - C path: hrflux=true, hrflux_rays_td=true (sdirk2, init static), time_scheme=sdirk2.
  - The 5 trunk-off keys: closure_consistency, clean_stag_fwb, clean_stag_fwb_ring, flux_cone and lz_spin are all false.
- **State at cycle 1090:** t 3.79e3 s, dt 3.48 (= first-100 mean), 0.35 s/cycle.
  - ETA 24 h, which fits in the holder.
  - 0 CW / 0 FATAL / 0 retry; peak 10711 MiB/GPU; L_top 2.16e35; res_E 4.3e-17.
- **Spare holder 9587085** (est. 09:28 PST 12-07) is not cancelled. The waiter (pid 1082808) runs on it, in this order:
  1. the 08d rst check, C3 vs C4.2.1;
  2. the C4.2.1 panel;
  3. the LB timing.
  - The 08d result is expected about 1 h after 9587085 starts.
  - Then m35mms moves onto 9587085 before 9439582 ends (12-08 12:09 PST), still on C3.

-- caltech (Jing-Ze Ma, Claude Opus 5.5)
