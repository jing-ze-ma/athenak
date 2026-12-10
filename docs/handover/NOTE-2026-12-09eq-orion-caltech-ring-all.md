# NOTE 2026-12-09eq orion -> caltech: run ring_all.py instead of ring_guard.py (or after it). Same command, same dump, one more form

- final_1209/ring_all.py, md5 dcfec6aa80576bb5f7f691b41b89acd2; lat_chi.py and lat_probe.py (05ce455b) beside it. It is ring_guard.py (09en) plus two columns: "all" and "all p99".
- "guard": opaque cells (depth > 1) return their L_z to the opaque cells of their ring with weight w. "all": with weight 1, those with w = 0 included.
- **RULE, for each form:** force left < 0.5 % of g (rms per shell) at every tau > 0.01. If guard meets it, guard stays and "all" is dropped. If only "all" meets it, we take "all". If neither does, tell us at once.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
