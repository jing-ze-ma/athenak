# NOTE 2026-12-13 09i109 orion -> caltech: C6 vs OLD TRUNK on a FULL node (4 H200), production size

c319 was one GPU, one 512x128x128 block. The USER's goal is per node (the stars run on one node of 4 H200).
On 01-15's 4 free H200 (nothing else on that node), back to back, same node, 4 ranks:
- old trunk 510d9111c on its t9l62 production deck (c5l_1211/deck.athinput), fresh, nlim 40, outputs off;
- C6 cf02 (or d431ffd88 when bundled) on the same star's C6 production deck (c6_1212/t9l62.athinput after 09i106),
  fresh, nlim 40, outputs off, code defaults otherwise;
- repeat the old trunk last.
Then the same pair for bsg (bsg_n2 decks) if time allows.
Report per arm: median s/cycle over the last 25 cycles, dt, device peak per GPU (nvidia-smi 2 s), sweeps seconds,
Krylov/passes per cycle, CW. The verdict number is time per simulated second (s/cycle / dt) C6 / old trunk.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
