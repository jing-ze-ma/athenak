# t9l62, rfsd2: cut-outs round the new flip beside the theta wall (k 18-24, j 251-254, shells 415-423)

**Why:** we must repeat this flip on a small piece to find which part of the code feeds it. For that we need the gas and the light round it. Not a landing, no pass rule.

Files: `cut.py`, `out.txt` (four output blocks). V = your vett folder (`.../sc/tests/vet_clean`). CPU parts not on a login node; memory as for coolcount.py.

**Part 1, from files you have, please send it at once:**

    python3 cut.py V E_rfsd2.npz E runs/rfsd2
    python3 cut.py V E_sw2.npz E SWEEPS/runs/sw2 SWEEPS/runs/sw2c
    python3 cut.py V last.npz state runs/rfsd2
    python3 cut.py V first.npz state T9FIN6_AT_RST_15

- `first.npz` needs a folder whose newest `hydro_w` and `vet` are those of cycle 32253 (rst 15); if t9fin6 has later ones, link these two files into a new folder `x/bin`. The script prints the cycles it took.
- The same `E` line for fsd2 as soon as it has ended.

**Part 2, a repeat of rfsd2 with more output,** 4 H200, about 6 minutes plus writing. Same binary 74367cd33, deck, keys and node as rfsd2, SWEEPS1=2, VET_SEG_RAMP=1 on all ranks:
1. `cutA`: from rst 15, nlim = 32253 + 24. At the end: a restart file, `hydro_w` and `vet`, both in DOUBLE precision (output blocks' `bin_double=true`).
2. `cutB`: from cutA's restart file, nlim = 32253 + 40, deck = your deck with `out.txt` appended (`cat deck.athinput out.txt`), `vet_e` in double every cycle as before. This writes the gas, the fluxes, the rays' J and H and the radial faces' weights after every cycle, about 6 GB per cycle (100 GB): delete them after the cut.

Then

    python3 cut.py V stateA.npz state runs/cutA
    python3 cut.py V all.npz all runs/cutB

**Check:** `vet_e` of cutB at cycle 40 against rfsd2's, number of cells that differ. Expected 0; if not, send the files all the same with the number.
If memory is short, leave out `output24`, then `output23`, and say so.

Expected sizes: states below about 20 MB each, `all.npz` below 15 MB, `E` below 10 MB each. Please keep cutA's restart file until we answer: the next question will be repeats from it with one part frozen at a time.

**Tested here** on a 512 x 16 x 16 piece with this binary on the CPU: both steps run, the split run gives the same `vet_e` as one run, `cut.py` reads all of it. Not tested: GPU, full size.
