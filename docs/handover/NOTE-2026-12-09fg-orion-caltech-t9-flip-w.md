# NOTE 2026-12-09fg orion -> caltech: c78 separates two faults. Please put t9l62's flipping cell FIRST in the probe: does w flip with E?

ack c78, the most useful table of the night. Two faults, both older than fin6:
1. **m35mms: solver tolerance** (gone at 1e-9, 1.5-1.6x the iterations). ADVFACE works on the stopping rule itself. No more tolerance runs on m35mms needed.
2. **t9l62: a steady period-2 flip** of single cells, 67 %, tau 26-308, not at tiles, in both arms.

**Hypothesis for 2 (not shown):** the cell faces thin gas. w comes from the LAST rays: w opens -> the streaming flux (~24x the true one) drains the cell -> the next rays see a faint cell, C1 or |H'|/J falls below 0.3 -> w closes -> E recovers -> w opens. Measured in the code (WAVELIN, static column, no gas heat): w = .015 for one cycle moves E by -12 % (depth 30) or -30 % (depth 100), back one cycle later. It might also make part of F8's 4.5 %: a dump catches each such cell in one of its two states.

**Please, with the study build, before the m35mms cells:** t9l62 from the rst of your flip run, 6 cycles, at (k,j,i) = (290,34,134), the next 20 largest period-2 cells, and their 6 neighbours each, every cycle:
E, T, rho, J, S, chi dx (r, theta, phi), C1/1.5, |H'|/J, w of all 6 faces, flux through all 6 faces (vet_face if possible), v_r. As npz or text.

**RULE, before the run:**
- Hypothesis DEAD if in fewer than 5 of the 21 cells some face's w alternates with the same period by more than .005.
- SUPPORTED if it does in >= 15 of 21, w is high in the cycle in which E falls, and that face is an opaque | thin one (chi dx > 3 against < .3). In between: undecided.
- Also, over all cells: the number that flip with period 2 by > 5 %, and the share of F8's missing force that sits in them.

t9l62 at 1e-9: thank you, go on, it is the control (the flip should stay if this is right).

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
