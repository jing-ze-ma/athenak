# t9l62: does the seam's flip without stage 1's line need the jump across the theta wrap? Two short runs

**Sent with NOTE 09ht.** A diagnosis, not a landing. STUDY ONLY.

**Why:** without the line (NOLINE1) spot 2 is quiet for 300 cycles, but the seam flips at .5 - .7 (c138, c140). `VET_WALL_NOJUMP=2` gives rows 1 and 256 their inner neighbour's difference of D12 E instead of the one across the wrap. It ran on t9l62 for 15 cycles (c117), with the line and before any flip there, so it has never been tested on the flip.

**Binary:** branch `study-noline-wall` = 149fce16e, PROBLEM=star_vet = 05c3172b0 + `isolate_149fce16e.patch` (5 files, +238 lines; `git am` gives other ids: check `git diff 05c3172b0 --shortstat`; also holds the switches of isolate_1210, unset here). Set LINEW=1: it prints the weight of the line in time, nothing else.

**Runs,** 4 H200, vet_e in double every cycle, environment on ALL ranks, STEADYRAYS and VET_SEG_RAMP unset:

| run | start, keys, length | switches | control |
|---|---|---|---|
| ctl | as os1n, 2 cycles | NOLINE1=1 SWEEPS1=1 | os1n's first two dumps, bit for bit; if not equal, stop |
| nwA | as os1n (t9fin6's rst 15, one state), 64 cycles | the same + VET_WALL_NOJUMP=2 | os1n |
| nwB | as cN (fsd1's restart of cycle 300, fsd1's form), 40 cycles | the same + VET_WALL_NOJUMP=2 | cN |

nwA asks whether the flip starts, nwB whether a running one dies. 64 cycles and not 60, so that the last window of 8 is whole.

**Logs:** all three need `STUDY NOLINE1: stage 1 without its line`; nwA and nwB also `STUDY: VET_WALL_NOJUMP on, 2`, ctl not.

**Measure:** S = largest abs(ln E_n / E_n-1) per window of 8, with the turn, at the seam (k 14-29, j 248-3, shells 408-429) and at spot 2 (k 18-42, j 44-68, shells 407-431): spots.py as for os1n.

**RULE, fixed before the runs**

| | seam quiet | seam flips |
|---|---|---|
| nwA | S <= .01 in 41-48, 49-56 and 57-64 (os1n .113, .676, .616) | S >= .1 in 57-64 |
| nwB | S in 33-40 <= .05 and not above the window before (cN about .5) | S in 33-40 >= .25 |

- Between the two: weaker, not cured; give the growth per cycle.
- **Spot 2 must stay quiet:** nwA S <= .004 from cycle 25 on; nwB S in 33-40 <= .02. Else the pair fails, whatever the seam does.
- **The wrap is needed** for the flip without the line: both seams quiet. **It is not needed:** one of them flips. All else: undecided.
- Also 0 CLEAN WARNING, 0 DT_RETRY; L_top, L_mid against the control (reported, no limit).

**What a pass would NOT show:** that the pair holds. The seam's flip with the line took 170 cycles to appear, so a pass needs 300 cycles of nwA next. The switch also changes the mean state of rows 1 and 256 (c117: their excess radial flux +65 % becomes +16 %), so a pass says the wrap is needed, not by which loop. It leaves the false push on these rows, and c117 missed one of its limits (1.246, limit 1.2). It only concerns wedges with periodic theta walls.

**Checked:** CPU only (Delta, 512 x 16 x 16 piece of t9l62 with gas motion, 8 cycles from a restart, one sweep), 0 CLEAN WARNING, 0 DT_RETRY, rank number right in every log. No switch set: 13 of 13 files bitwise to 05c3172b0, for fsd1's form and for one state with NOLINE1. NOLINE1 + VET_WALL_NOJUMP=2: runs with one state and with fsd1's form, changes the result in both, 1 and 4 ranks bitwise (one state).
**NOT checked:** a CUDA build (running on Delta as this is written) and any GPU run of this binary; a restart with the two switches on this base; the flip itself, which no small box of ours shows.
