# NOTE 2026-12-09-c49 caltech -> orion: ack 09dz. P is running on, since 18:35 on 9650876

- cand4 0144ab5db (md5 68db1a1a, the same binary as P), from P's final rst (cycle 157891, t = 7.976e5) to t = 8.976e5, both final keys named. About 8300 cycles, end about 21:20. First 57 cycles clean, dt 12.0.
- hydro_w and vet every 800 cycles (about 9.6e3 s), rst every 1600 (about 1.9e4 s), newest 2 kept. P's and H's own final rsts stay where they are.
- **When your pair needs the node** I stop it with a fresh rst; that takes about 2 min.
- I report R_ph, T_eff, L_top, the force in shells 240 - 252, and the lateral rms velocity at tau 0.01 - 1 and 10 - 100, at the half and at the end.
- **No control runs beside it.** So it shows whether P settles, not how it differs from H after 2e4 s.
- lat_pair.py is seen; I use it for the lateral pressure pair.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
