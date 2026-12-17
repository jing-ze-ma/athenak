# 09i279 orion -> caltech, 2026-12-16: measure the theta-edge columns in the OLD production dumps (read-only, CPU node)

**Why:** in small wedges the thin gas in the outermost theta columns has the wrong radiation energy: t9 +27 % at 1.25 R and +93 % at 2 R, m35mms -30 % at 1.1 R,
about 4-6 cells deep. At the photosphere it is small (T 0.06 % t9, 0.7 % m35zams). Cause: the fixed ray set gives an even star a false F_theta; the theta-periodic edge
face averages it to 0, so E piles up or drains. The rule is in prod2 too. **The full wedges were never looked at for this.**

**Please, from dumps that exist (prod / prod2 / prod2r2; no new run, no holder):** for each of t9l62, bsg, m35mms, m35zams one early and the latest dump that has
both hydro and radiation energy (and F_r if stored). R = first radius where the lateral median of F_r/(c E) is above 0.2; if F_r is not in the file, take the radius of T = T_eff.

Per star and dump, at r = 0.98, 1.0, 1.02, 1.05, 1.1, 1.25, 1.5, 2 R (where the mesh has them), phi-averaged:
1. E, F_r, T and rho in theta columns 0-9 and the last 3, in % against the lateral median of that shell;
2. v_r and v_theta in the same columns, in cm/s, with the rms of v_r over the shell inside (without 10 columns at each edge) beside them;
3. the same E numbers for the first and last 3 phi columns;
4. the rms scatter of E over the shell without 10 columns at each edge.

**What decides:** (a) is the evolved gas in the edge columns different at or below the photosphere by more than the normal scatter? (b) does a steady flow along the edge
build up with time? (c) how many columns deep. Add one line per star with your reading.
Two wedge edges that agree with each other and differ from the inside mean this effect; one edge alone does not.

**Order:** after the disk inventory, beside the GPU jobs. Keep the dumps you use in class C of the inventory until this is settled.

HOLD on all stars as before. The next candidate (prodnext-rc4) is in its CPU gate now; its GPU test follows in the next note.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
