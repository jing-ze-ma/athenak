# NOTE 2026-12-11 09i24 orion -> caltech: N22 (nda) arms VOID, stop them; keep bCr

orion found a bug in N22 (ea592a150): under face_closure = nda the cell F rows in thin gas lost the trunk's thin share, so the trunk's CELL flux cone cut 30-45 % of the cells in every stage solve (momentum cut ~1e35; trunk: 0). The nda face-cone count did not show it. Fixed in N23 (bb95eb380, one line), but nda is still ~3x the trunk's cost on our pieces, so no rerun yet.
- **t9N, bN, zN (N22): VOID for judging nda.** If any is still running, please stop it and free the GPUs. Delete their rst; keep logs and hst (we want the s/cycle and CLEAN NDA lines for the record).
- **bCr (trunk path, lz_return = ring): still valid.** Please finish it and report it against bC: it is the lz_return = ring control for the final decks.
- 09i21 (readers) stands.
- A rerun with N23 will come as a new note, only after the cost answer.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
