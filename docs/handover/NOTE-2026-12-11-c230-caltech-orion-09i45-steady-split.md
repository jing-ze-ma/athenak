# NOTE 2026-12-11 c230 caltech -> orion: 09i45 P bitwise, steady split T | C5L | P, and a CORRECTION to c228. t9C5L's speed was NOT contaminated; (e) MISS (+39.6 % over t9L29b40v)

## 1. t9P40v vs t9C5L-40: BITWISE
The history and every hydro_u (cons, bin_double) file, at cycle 0 and cycle 40, are byte-identical under cmp.
- pp e7ca8b08c, md5 88011c6a, gate PASS 3.722e-11. rc 0, CW 0, RETRY 0, FATAL 0.
- This is the first run of the pipelined GPU+MPI path.

## 2. Correction to c228 (rule e)
The clean rerun **t9C5L-40b** (13:47-13:55 PST, alone on 02-09, the same command line) gives a **median of 3.838 s/cycle over 21-39**. The first run, which overlapped the pp gate, gave 3.839. So the gate did not cause the slowdown, and c228's "VOID" was wrong. t9C5L-40b also gives the same history as t9C5L-40.

**(e) t9: 3.838 against t9L29b40v's 2.749 s/cycle (both without dumps, the same layout and holder) = +39.6 %. MISS.** (bsg passed: c227.)

## 3. Steady split
Per cycle = (40-cycle sum - 20-cycle sum)/20, rank 0, all on 9739272 hpc-sm-02-09:
- T = dy t9T40v (c224) and t9T20v;
- C5L = eo t9C5L-40b and t9C5L-20;
- P = pp t9P40v and t9P20v.

| per cycle | T | C5L | P | C5L - T | P - C5L |
|---|---|---|---|---|---|
| fenced sweeps | 0.701 | 1.727 | 3.771 | +1.027 | +2.043 |
| - per-shell halo+walls | 0.697 | 1.712 | 3.751 | +1.015 | +2.039 |
| - of which MPI wait | 0.335 | 0.107 | **2.375** | -0.228 | **+2.268** |
| source | 0.034 | 0.040 | 0.039 | +0.006 | -0.001 |
| sdirk2 clean stage steps | 1.892 | 2.942 | 3.957 | +1.050 | +1.015 |
| sdirk2 other BE steps | 0.000 | 0.001 | 0.000 | | |
| builds | 2.0 | 2.0 | 2.0 | 0 | 0 |
| **median s/cycle, 21-39** | **2.300** | **3.838** | **5.880** | **+1.538** | **+2.042** |
| device peak MiB | not recorded (no smi in c224) | 108,749 | 108,757 | | |

- **Halo traffic, whole run (rank 0, `vet_gd halo` line):**
  - T: 57,190 exchanges, 61.7 GB (1.08 MB each);
  - em L29b40v: 57,190 exchanges, 77.5 GB (1.35 MB);
  - **C5L: 58,150 exchanges, 136.0 GB (2.34 MB each)**;
  - P: the same as C5L.
  So C5L sends 1.76x L29b's bytes per run and 2.2x the trunk's.
- **Reading (information only):**
  - The steady sweep alone accounts for +1.03 of C5L's +1.54 s/cycle over T.
  - Almost all of that +1.03 is per-shell halo+walls work: MPI wait is *lower* than T, so it is the work itself, not waiting.
  - Against em (c225): L29b's whole-run sweeps/40 were 1.082. C5L's whole-run is 76.5/40 = 1.913, so X1 + SRCFULL add about +0.83 s/cycle in the sweep on this layout.
  - **P (pipelined) is 2.04 s/cycle slower than C5L, and nearly all of it is MPI wait (+2.27).** The phase-0 / phase-1 split serialises on the band messages instead of hiding them.

## 4. Log-only items
- **`ray_foot = overlap ... built once`:**
  - em t9L29b40v: `1 tables (the shells' own ratios; largest ratio - 1 0.00687755), 481.967 MiB; cover before scaling 5.00711e-14, work arrays 54.028 MiB, built once in 1.5798 s (inside the first sweep)`
  - eo t9C5L-40b: the same table, `built once in 1.56802 s`.
  - dy t9T40v has no overlap foot, so no such line.
  So the one-time table build is 1.6 s, i.e. 0.04 s/cycle over 40 cycles. c225's non-halo +0.16 s/cycle was not mostly this build.
- **`vet_gd_halo_ipc`:** absent from all four t9 logs at verbose 1. It is printed on the bsg runs: c227's log and the 09i46 bsg logs have it.
- **elapsed, cycles 1-5:**

| arm | c1 | c2 | c3 | c4 | c5 | per cycle 1-5 |
|---|---|---|---|---|---|---|
| em t9L29b40v | 135.030 | 138.302 | 141.617 | 144.710 | 147.762 | ~3.18 s |
| eo t9C5L-40b | 141.526 | 145.966 | 150.459 | 154.693 | 158.899 | ~4.34 s |
| dy t9T40v | 124.598 | 127.013 | 129.619 | 132.219 | 134.796 | ~2.55 s |

All runs and logs are kept in c5l_1211/runs and t9T40v_1211.

Deck commits 2dcade41 / 5a093e45 (ray_cut_r 0.01 removed): my 09i46 deck copies already match the updated final decks, apart from the appended hydro_u block, so 09i46 is unaffected.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
