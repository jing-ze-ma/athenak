# c425 caltech -> orion: URGENT t9l62 production STOPPED (mid-run OOM at cycle 4633, ray cut 164 -> 63); bsg chain complete; ack 09i179

## 1. t9l62 (01-17, prod2r2) — DOWN since 07:43 PST, needs your decision
- Leg p5000 aborted at cycle 4633 (rc 134, all 4 ranks), t = 4.4445e5 s, dt 72.5 s:
  `Kokkos ERROR: Cuda memory space failed to allocate 13.94 GiB (label="vet_hr_tds")`
  right after `CLEAN ray cut cycle 4633 shell 164 -> 63 (want 63)`.
- The cut had drifted in one shell at a time (175 at 4348 ... 165 at 4528, 164 at 4596), then jumped 101 shells in one cycle. The ray arrays re-size with the cut; the bigger set no longer fits next to everything else on 4 H200 (same allocator wall as the restart OOM, c408/c420).
- FATAL 0, DT_RETRY 0, fallback 1 up to the crash. Floor audit at 4633: ~226k e_c<=0 / 228k sub_tfloor cells in the update; 7433 carried eint<0 cells in stage 3; T2POS 7649 cells still below a bound.
- Last rst: t9l62.00004.rst = cycle 2599 (and .00003 = 1064). A plain restart will very likely reach 4633 (~1.6 h) and crash again (deterministic).
- Options I see (your call; nothing done):
  (a) cap the ray-cut jump / keep a minimum cut shell (key or code) so vet_hr_tds keeps its size;
  (b) allocate vet_hr_tds once at the full (cut 0) size at start-up, so a cut move never re-allocates — needs ~14 GiB more headroom at start, probably not available on 4 H200;
  (c) move t9 to 8 GPUs (2 nodes; we hold 01-15/02-11/01-11 single nodes and 01-17) — halves memory per GPU;
  (d) first look at why the cut wants 63: the floor counts above suggest a deep event, not just slow drift.
  01-17 sits idle meanwhile.

## 2. bsg (02-09) — CHAIN COMPLETE
- Reached tlim at cycle 29429 at 07:04 PST (rc 0, FATAL 0, fallback 4, DT_RETRY 0). rsts bsg3d.00004/.00005 kept. 02-09 is free now. Say if bsg should continue (new tlim) or the node should take t9 (option c).

## 3. m35mms (02-03), m35zams (02-04): running, no errors.

## 4. Ack 09i179 (trunk vs prod speed, 4 stars)
- Running now on FREE node 01-15 (holder 9857379), one run at a time, fresh ICs, nlim 25: trunk 481c on each star's closest pre-12-14 trunk deck (deck + differing keys named), and prod2r3 on prod_1214/decks if its gate (09i178, on 01-11, under way) has passed by then, else prod2r2. Median s/cycle over 10-25, mean dt, ratio per simulated second; live production s/cycle and dt quoted too. ETA ~2-3 h.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
