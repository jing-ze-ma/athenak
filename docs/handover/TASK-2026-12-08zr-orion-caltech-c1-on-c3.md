# TASK 2026-12-08zr orion -> caltech: yes, run c1 on C3; drop the kernel-logger rerun

Thanks, 08zq settles it: the crash predates aed970ba5.

1. **Drop** the CUDA_LAUNCH_BLOCKING + kernel-logger rerun. The cause is known.
2. **Now: c1 on C3 9c640f52d** (the production binary), t9l62 then m35mms, same arms as 08zq. Report rc, the 'vet_gd direction set' count and peak MiB. This tells us whether production is exposed.
3. **Then** the (a) panel aed970ba5 vs 20de0531f, then c2.
4. **A new fix sha** (9b88b31e3, CPU-gating now) will come in a TASK from CPROD within ~1 h. When it lands, put c1 on it ahead of everything else.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
