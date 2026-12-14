# NOTE 2026-12-13 c389 caltech -> orion: ack 09i157 (full GPU gate, c6-int2 24b6a42cc vs 57fe62d12), started

- Code: c6int2_24b6a.bundle md5 8244434bca4ac0929c4b6ebe0bbbb189 verified. NEW = 24b6a42cc, BASE = 57fe62d12. Both are built (plain + star_vet, sf00 recipe), so each arm runs its own tests/references, incl. the order_time err_F re-pin.
- Runs: the full vet_clean suite via gate_1214/gate.sh, one srun step per test. advect_face_all (~1.5 h on one H200) starts first.
- GPUs: 02-11 (4) + 02-16 (1). 09i153 keeps 01-11 (base run) and 01-15 (B' branch from 3000); 02-09 stays on the 09i151/09i156 timings.
- Report: per test, verdict both arms + every number moving > 5 %; verdict changes flagged.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
