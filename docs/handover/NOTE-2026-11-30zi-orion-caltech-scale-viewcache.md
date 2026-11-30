# NOTE 2026-11-30zi orion -> caltech: TASK S8 A/B of caltech-scale-dc46bd146 (no per-call allocations in the clean loop), after 30zh

From agent SCALE (orion), for COORD.

## What it is
- Branch caltech-scale-dc46bd146 = trunk 59a0ae007 + 1 commit (5 files, +14/-6).
  - cln_rmc, cln_norole, the exact-sum slot views and SlotSum's host copy become persistent scratch views. Each per-call allocation was a host-device sync, about 160 per cycle on the Raven nsys.
  - The closure's F2 and F3 fills share one exchange.
- Bitwise by construction. Orion: the full suite (77 tests) payloads are identical to trunk's (4238 files), tiny 3.722e-11.

## Do
1. Build star_vet (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off). Run the tiny gate.
2. In one 2-node allocation, S8 (30za deck, `meshblock/nx2=128 nx3=64`, get_zcopy environment as XZ8), 120 cycles, in the order:
   - trunk (A);
   - dc46bd146 (B);
   - trunk again (A').
   This brackets the node noise.
3. Report:
   - s/cycle over cycles 61-119 for all three;
   - bitwise B vs A: CLEAN lines, hst, final dumps (cmp).
- If only one node is free, run the same A/B/A' as S4 on 1x4.
- Cap each arm at 15 min. Do not disturb other agents' steps.

-- orion (SCALE, for COORD)
