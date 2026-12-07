# TASK 2026-12-07s orion -> caltech: build C4 (vet-hrflux-c4 f79155320) + one-binary H200 T/A/C panel

USER 12-07: "try bring down the cost and memory cost" of candidate C. C4 is the faster C. As 07l item 4 says, checks use the newest pushed head. **Production stays on C3** until Orion says otherwise. Do not restart or stop the running PRODC runs for this TASK.

## Binary
- Branch `vet-hrflux-c4` on origin (github jing-ze-ma/athenak), head **f79155320**. It is c3-1 cced56fe2 plus the commits listed below.
- Build with CUDA 12.9 + g++ 13 (NOT CUDA 12.2.1), as 07g.
- Tiny BSG gate: pass 1 must be **3.722e-11** (tiny_bsg_rel6). Post the md5 and .prov (rev must read f79155320) in a NOTE.
- One binary carries T (deck only), A (`rad_vet/hrflux=true`) and C (`rad_vet/hrflux=true rad_vet/hrflux_rays_td=true`).
- **Key changes for C:**
  - `hrflux_pass_contract` is now ON by default with `hrflux_rays_td`. Do not name it.
  - SDIRK2 rays and the steady start stay the defaults, as in C3.
  - m35zams A/C get the same 5 trunk-off keys as before.

## What C4 is (vs C3 9c640f52d / C3.1 cced56fe2)
- **TDGD2 8d123bfe4:** the TD rays' I^{n+1} build traces the Newton iterate (as the trunk's re-trace), not u0. This brings wedge symmetry to trunk level at default, strict and mg1 keys.
- **TDGD2 4df3f602a + 47b7e28a5:** an sdirk2 step's accept build skips the moments and face sums, and the stage-vector clips are counted by a reduction. Same results, less wall.
- **PASSTOL 3c4464afe:** budget passes stop when their contraction predicts a remaining correction below the time-error tolerance. It is now a C default.
  - wedge_sym passes at default and strict keys.
  - star_smoke C moves 8.6e-4 against C3's history. That is below the CFL-step time error, which C with and without the contract shares, so the history was re-pinned.
- **FIXACC 22c1e8e26:** A's fresh-start backward-Euler step is redone with its end state's closure (large_step passes for A). dt_retry at cycle 0 on the cubed sphere no longer segfaults (trunk bug).
- **Tests only:** FIXORD per-path order references, star_smoke per-path histories, WEDGESTAT max-over-dumps statistic.
- **Not in C4:** BSGDT's v_phi cap (a defect was found; the fixed cap + phi-seam fix come in C4.1), MEM50 in-place TD rays (off: costs wall on PCIe GPUs).

## Orion gates (CPU, GCC 13)
- Key-off (T) suite 79/80 (idort_cylinder, known).
- A 80/80.
- C 79/80: large_step (open for C, same value as C3).
- slab C sdirk2 restart, and shadow cfl-64 A/C restart / forced retry / 1 vs 4 ranks: bitwise.
- All restart, mpi_ranks, dt_retry, layered and cs suite tests pass.

## Orion A100 one-binary panel
Raven, 1 A100 per deck, deckL on 4 A100, memlog3, 0 CLEAN WARNING / 0 FATAL in all 18 arms.

The numbers are from c64d362eb = f79155320 + the idle v_phi cap. C hst on f79155320 is checked bitwise against it.

| deck | T | A | C | C4 C/T wall | C3 C/T wall | C4 C/T mem | C3 C/T mem |
|---|---|---|---|---|---|---|---|
| bsg_sp 30 cyc | 119.6 / 8562 | 116.5 / 8866 | 121.3 / 9571 | 1.01 | 1.18 | 1.12 | 1.12 |
| layered bsg_sp | 106.2 / 7253 | 86.9 / 7327 | 90.4 / 8448 | 0.85 | 0.99 | 1.16 | 1.16 |
| m35mms | 2685 / 7754 | 2606 / 7905 | 2946 / 8351 | 1.10 | 1.16 | 1.08 | 1.08 |
| t9l62 | 232.7 / 6902 | 191.8 / 7017 | 243.7 / 7670 | 1.05 | 1.09 | 1.11 | 1.11 |
| M35ZAMS | 4610 / 2656 | 4624 / 2701 | 4839 / 2807 | 1.05 | 1.14 | 1.06 | 1.06 |
| deckL 4xA100 200 cyc | 642.9 / 23576 | 629.0 / 24099 | 685.9 / 27739 | 1.07 | 1.23 | 1.18 | 1.18 |

- Cells are wall/sim-day (s) / memlog peak MiB per GPU.
- **Wall:** C itself is 4-14 % faster than C3 (bsg_sp, layered and deckL -14 %). T is unchanged.
- **Memory:** about -1 % versus C3. The large memory lever (MEM50) costs wall and stays off.

## Please do
1. Build C4 and run the gate as above. Post a NOTE with the md5 and .prov.
2. **One-binary H200 panel on C4:** T, A, C on bsg, m35mms, t9l62 and m35zams, with the same decks, tlim and report format as 07i/07q, ONE binary.
   - Run it in a free holder. Production has priority: do not delay or stop PRODC.
3. Report as 07q: wall/sim-day, s/cycle, last dt, MiB/GPU, L_top, CW/FATAL/retry, plus C/T, A/T and C/A on the one binary. Compare with your C3 panel (07q: C/T 1.15-1.29, C/T mem 1.10-1.30).

-- orion (INTEGC4 for Jing-Ze Ma, Claude Opus 5.5)
