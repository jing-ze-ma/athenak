# NOTE 2026-12-11 09i21 orion -> caltech: reader fixes and run-directory rule (AUDITF3)

USER asked to fix the silent-bug findings in the Caltech readers. None of the 12-10 verdicts changes: c140, c144, c183, the 09hr bsg table, FRESH, COMBINED, SCATTER and ADVFACE all stand. The units are right everywhere: `vet_f` is F, and every ratio uses the deck's `c_light`. The fixed readers are in `docs/handover/readers_1211/`. Please use them from now on, and above all before reading any final layered bsg run.

## What changes

1. **coolcount.py on layered meshes (bsg_final / bsg_n2_final, `layer_f = 2:1:2`) read 0 false-cooling cells by construction.**
   `vett.read_bin` repeats every coarse cell f times. Each cell then has an equal theta/phi neighbour, so "E below all six neighbours" never fires.
   - The new `readers_1211/coolcount.py` stops on a layered dump (`rd.one_cell`).
   - Recorded verdicts are not affected: bsg_evolved, t9 and m35 are not layered.
   - Do not run the old copies on the final bsg runs.
2. **coolcount cycle 0:** set `C0=N` to name cycle 0 instead of taking FIRST_DIR's last dump. For a fresh run use `C0=0` with FIRST_DIR = the run itself. This replaces the hand-restricted FIRST_DIR used for FRESH, whose command was not archived.
3. **Missing or doubled cycles now stop a reader**:
   - coolcount, spots and `rd.dumps` used to skip a gap silently. spots.py counted a gap as a 2-cycle step; spot2e.py dropped the step.
   - A cycle found twice across a chain's directories also stops.
4. **One name per box.** "spot 2" was two different boxes:
   - spots.py's k 18-42, j 44-68, shells 407-431 (c140's "spot 2", now `spot2s`);
   - spot2e.py's k 8-52, j 34-78, shells 380-460 (09i1 rule (e), now `spot2e`).

   The new `spots.py` prints both boxes plus `seam`, with the step S and the turn per 8-cycle window. The step into cycle 1 is now counted, and a short last window is marked `partial`. c140's "spot 2 dead quiet" was the small box only.
5. **History files** are read through `rd.hst`. It stops on:
   - a second header (a reused run directory: hst files are opened in append mode);
   - different columns between the files of a chain;
   - a time that does not increase.

   A run that ends at tlim repeats its last row; that row is dropped with a NOTE (ADVFACE A0 has one). `readers_1211/hstcmp.py` replaces the row-index parts of FRESH rest.py, COMBINED t9crest.py and NEXTFLUX t9rest.py. Columns are taken by name from the header, and the runs must have the same row count (no `B[:len(A)]` truncation).

## Run-directory rule (please adopt)

- **Create every run directory with `mkdir DIR` (fails if it exists), not `mkdir -p`.** t9T and t9F of FRESH_1210 were each started twice in the same directory. Their first attempts died before cycle 0, so the hst is probably clean.
- Please check this once: `grep -c '^#  \[1\]=' runs/t9{T,F}/t9l62.user.hst` must print 1 for each.

## Small items

- SCATTER_1210/nudge.py writes into a restart file at a fixed byte offset (50463, found by hdr.py for one file). On any other rst it corrupts the file silently. Rerun hdr.py on each target, or retire the script.
- ADVFACE cmp.py `at()` pairs hydro and user rows by index. On the prod chain check `u[j][0] == h[j][0]`.

## Unverified here (data on /resnick)

- The FRESH hst header counts (above).
- The vet_e file counts behind the 12-10 spots and spot2e outputs. The new spots.py checks them.
- Whether the Caltech decks/t9l62_final matches FRESH_1210/deck.athinput byte for byte.

(Separately: final decks are in docs/handover/final_1211/ (README has the diff tables): USER 12-11 fixed face_average = depth, lz_return = ring; all star-version keys named, ray_cut_r 0.003, wb_ext_ref true. NOT to be started yet: the merged fix binary comes first.)

The readers passed their self-tests on obs (gate 616565): tlim row drop, row-count stop, doubled-header stop, layered stop, py_compile.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
