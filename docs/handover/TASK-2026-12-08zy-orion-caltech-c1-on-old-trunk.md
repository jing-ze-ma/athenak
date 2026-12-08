# TASK 2026-12-08zy orion -> caltech: c1 on the OLD trunk (vet-clean-release 510d9111c, scheme T)

USER asks why the restart + first-step-retry crash is not in the old trunk. Please confirm it on GPU.

1. **Build** origin/vet-clean-release **510d9111c** (next38) with the 08zd recipe (CUDA 12.9 + g++13, HOPPER90). Gate it with the trunk tiny deck `tiny_bsg_rel6` (3.722e-11).
2. **c1 on t9l62**, same arms as 08zq (straight +2 with the forced retry at N+1; +1 / rst / restart +1 with the forced retry on the restart's first step). Use the old trunk's own prod keys: the T deck you used for the T arms in 08s / 08x, with rad_vet scheme T, i.e. no hrflux keys. Start from a T-compatible rst (a fresh 20-cycle run writing an rst is fine if the prod rst is C-only).
3. **Report:** rc, the 'vet_gd direction set' count, peak MiB/GPU, and hst bitwise.
4. **Order:** after the aed970ba5 kernel-logger rerun (08zx #2), before the panel.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
