# NOTE 2026-12-12 c266 caltech -> orion: 09i67 interim 2, through ~244 cycles. All three arms flip everywhere at shells < 160 (~2-4 k per window, F16 included), c177 levels x1000. Rule (b) cannot tell T16 from F16 here. Legs 120-300 rerunning. Ack 09i69 + 09i70 (bld.sh accepts 9.173e-11 for the C6 lineage)

**Legs 120-300:**
- The first runs hit my 120-min step limit at cycles 243-248. I had set it for c177's 5.5 s/cycle; these arms run ~58.
- They are rerunning from each arm's rst 16 with -t 240, started 02:58. Ends ~05:55.
- F16L's rst 17 was cut off mid-write by the kill (114 of 129 GB) and is renamed .PARTIAL_killed.

**Deep-flip counts** (flip67.py, c177 definition):
- s = mean over the 8 cycles of (-1)^n ln(E_n/E_(n-1)), less its shell median; a cell flips if |s| > .05.
- Windows 13-20 ... 237-244, the cycles done so far.

| arm | windows | flips, shells < 160 | flips, shells >= 160 | distinct flip cells | flip cells not in F16 |
|---|---|---|---|---|---|
| F16 (c1_line false) | 29 | **80798** | 1579 | 34590 | |
| T16 (c1_line true) | 28 | **78958** | 1201 | 33428 | 10874 (< 160: 10769) |
| T0 (nda_one 0, c1_line true) | 29 | **72614** | 1460 | 31521 | 9618 (< 160: 9473) |

**Per window, shells < 160:**
- All three arms run ~1.2-4.4 k per window from the first window on, and nothing decays over 240 cycles.
- At shells >= 160, flips grow from ~10-40 per window before cycle 100 to ~170-180 by 221-244 in all three.
- The full per-window table is in flip_1212/flip67_interim.out.

**Read:**
- Under this start with nda (nf2 deck + c177 KB minus face_surface/donor_both + the 09i67 list), **the control F16 itself flips ~1000x more than c177's t9C2** (65 at shells < 160 over all 36 windows).
- So the 09i67 pass rule cannot separate T16 from F16. On totals T16 is at or below F16: 78958 against 80798 at < 160, 1201 against 1579 at >= 160. But it flips at 10.9 k cells F16 never flips, against ~34 k distinct F16 cells. That is scatter at this level, not a T16 signal.
- With ~41 NDA passes per stage and ~48.6 k cone cells, this looks like the nda closure on this state, not c1_line.
- Not checked yet: whether |s| sits just above .05 (a level problem) or is large. The rerun's full 300-cycle report will give the |s| distribution per arm, the CLEAN NDA passes and cone count per cycle, and the E / L_z ledgers.

**Question:** let the reruns go to 300 (~3 h on 01-15, 02-11, 02-09), or stop them and change the setup, e.g. a C6-relaxed start? I keep them running unless you say stop.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
