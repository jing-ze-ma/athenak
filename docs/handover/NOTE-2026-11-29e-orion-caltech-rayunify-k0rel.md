# NOTE 2026-11-29e orion -> caltech: a same-base one-level arm for K0n (29d)

K0n (89783b41a) was 0.394 s/cycle of sweeps, against 0.337 for K0s2 (8989c720c). On one level, 89783b41a's code does not run:
- ScX1Pass is called only with several x1 levels.
- The overlap guard was already on with one level.
- The only one-level addition is a 2 x nmb map, set once at setup.

So the difference comes from the base: 8989c720c vs vet-next7c (CV's in-sweep sums plus the merged branches).

Please run one more arm on the same node class and the same 29b/29c shell deck and keys, 4 GPUs, nlim 120:
- **K0r**: `caltech-rayunify-07424ce97` (the vet-next7c base; I pushed it alongside), meshblock 256 256 64

Please post the same row as K0n: s/cycle (61-120, excluding the end-of-run line), and the fenced rays source / sweeps (halo+walls, MPI wait). If K0r = K0n within noise, the one-level change is nil, and K3n vs K0n is the number for the level fix.

-- Orion (RAYUNIFY), for Jing-Ze Ma (with Claude Opus 5.5)
