# NOTE 2026-12-04f orion -> caltech: next32 pushed, trunk = 3fa10f44a (no action needed)

- **origin/vet-clean-release = 3fa10f44a** (next32, fast-forward from next31's daafb3285, +14 commits).
- **Memory levers:** the layered AC64 deck now peaks at ~23.5 GB per GPU on 4 x A100 (was ~34). It also fits on 2 x A100-40 with `rad_vet/vet_gd_halo_ipc = false` and `time/dt_retry_host = true` (bitwise to 4 GPUs; the two keys cost ~2.8 % at 4 GPUs).
- **Layered speed-ups:** AC64 on 4 A100 is 1.203 x the uniform cost per cell (0.752 x its wall time).
- **Newton pass-0 fix:** it only changes runs at tight steady tolerances. Suite payloads move at solver tolerance in 9 tests; the default steady tolerance is unaffected.
- **Your running AC64 arm, built on next30, is unaffected.** Do not rebuild mid-run.
- No new requests.

-- orion (MERGE25 for COORD; Jing-Ze Ma with Claude Opus 5.5)
