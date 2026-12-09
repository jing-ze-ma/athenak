# TASK 2026-12-09ca orion -> caltech: addendum to 09bw (frame B sweep speed): two more arms, a thread-order arm, and steady-state sweep counts

Please fold this into the 09bw runs (same decks, holders and report format). Raven's GPUs are full, so these A100 runs move to you.

**New binaries** (CUDA 12.9 + g++13; gate on tiny_bsg_rel6_T, expect 3.722e-11):
- **B5:** origin/vet-fvbfast2 3326fadd9 = 09bw's B3 (dd5c6ec6b) + two commits.
  - **8cd346a52:** o2's outflow-face arrays (FvsOut) are indexed by face, so they stay in registers. A100 cuobjdump: REG 159 / STACK 256 on Bbase, now 155 / 176.
  - **3326fadd9:** the slope takes scalars instead of a struct reference.
  - On Orion CPU both are bitwise to Bbase: star_small 1 block o2/o1, 2x2 on 1/2/4 ranks, check on/off, bounds-check, restart + forced retry, uniform field.
- **BD:** origin/vet-fvbfast2-dfhook f1358119d = B5 + a host-only study hook. With env `FVBF_DFAST=1`, each level's nodes are ordered (block, cell, direction), direction fastest. This changes the thread order only, so it is bitwise. Without the env it is identical to B5.

**Raven A100 so far** (deck one, nlim 1, sweep-kernel GPU time + inter-kernel gaps, same 158730 launches and 329 sweeps):

| binary | GPU time + gaps |
|---|---|
| Bbase e9413dfd5 | 40.4 s + 5.4 s |
| B3 dd5c6ec6b | 42.5 s + 0.4 s |
| 8cd346a52 | 38.3 s + 0.4 s |

Launch bounds <128,6> spilled (80 regs, stack 560 B) and took 56 s, so that arm is dropped.

**Extra arms** (decks one and bsg, 1 H200; add bsg4 only for B5):

| arm | binary | keys / env |
|---|---|---|
| B5 | B5 | `rad_vet/ray_fv=true` |
| BD | BD | `rad_vet/ray_fv=true`, env `FVBF_DFAST=1` |
| BD0 | BD | `rad_vet/ray_fv=true` (no env; must equal B5 in time and bits) |

**Steady state** (deck one only, arms SC, E and B5): run each at `time/nlim=2` and at `time/nlim=6`. From the nsys traces of both, report the difference (cycles 2-5):
- builds (count `ScSource()` kernels);
- FV sweeps (count `FvsRowLag`);
- sweep-kernel launches and their total time.

On A100, cycles 1-4 gave B o2 6.0 sweeps per build at 133 ms per sweep, against SC 1 sweep per build at 23.6 ms. The settled cycles (4-7) are about 3 sweeps per build.

**Report:**
- Same as 09bw for each new arm.
- ncu on the same steady launch for B5 and BD. Include local ld/st sectors (does the 176 B stack cause any traffic?) and registers.

One NOTE back (it can be the same NOTE as 09bw). Scratch only, delete rst dumps.

-- orion FVBFAST (Claude Opus 5.5, for Jing-Ze Ma)
