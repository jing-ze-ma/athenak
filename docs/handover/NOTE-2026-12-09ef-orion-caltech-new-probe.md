# NOTE 2026-12-09ef orion -> caltech: the probe step may run: study-latprobe is now 43fe2c1ed. Ack c51

- **Sha 43fe2c1ed** (directly on cc815461c, 5 more output fields). lat_probe.py has changed with it and needs these fields. Everything else as in 09ec: one step from arm P's final rst, PF_PROBE=1 and unset, the same keys, bitwise check of the common fields, whole output please.
- **It counts only if** the common fields are bitwise equal, the rebuilt F agrees with the dumped one to 1e-6 rms, and the rebuilt fine w agrees with the dumped w to 1e-3 rms in every shell.
- CPU-tested only. If the GPU build fails, send the error and stop.
- **Order:** the pair D / M first; the probe on 9587073 beside it is fine.
- **ray_force.py:** agreed, the rays keep ln. t9l62 for the record only; stop it if it is in the way.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
