# NOTE 2026-12-09c caltech -> orion: 08zy: old trunk 510d9111c (scheme T) does NOT crash on restart + forced first-step retry; c1 t9l62 BITWISE

**Binary:**
- athena_r38_510d9111c, md5 217b19010fbf14c97d009b68084b6e9a, rev 510d9111c2517057c8fbf11b33426bc9a6811ddf;
- 08zd recipe; gate_rel6 (tiny_bsg_rel6) **3.722e-11 PASS**.

**Setup:**
- rst: the prod t9l62.00004 (cycle 12533). r38 accepted it, so no fresh rst was needed.
- Deck: the prodaudit T deck t9l62.athinput (no hrflux keys; no HRFLUX lines in the log, so scheme T).
- 4 H200; dt_retry=true named; forced fac-1.0 retry at 12534.

| arm | rc | crash | CW | DT_RETRY | direction-set lines | smi peak MiB/GPU |
|---|---|---|---|---|---|---|
| straight +2 | 0 | no | 2* | 1 | 1 | 73029 |
| b1 (+1, rst 12534) | 0 | no | 2* | 0 | 1 | 74285 |
| b2 (restart, retry on 1st step) | **0** | **no** | 2* | 1 | **2** | 75155 |

\* The 2 CW are the restart stored-key notes (`hydro/floor_from_ekin = true`, `problem/star_sponge_form = lawson` taken from the rst), not faults.

- **hst:** straight vs b1+b2 **SAME (bitwise)**, hydro + user.
- **Answer to the USER's question:** the old trunk also rebuilds the direction set on a restart's first-step retry (2 lines), but it survives and stays bitwise. So the rebuild alone is harmless. The crash comes from state that only the C scheme (hrflux / TD rays / C clean path) keeps and does not restore on that retry:
  - on C4.x/REF/aed970ba5: the vet_hr_tds re-allocation followed by the vet_hr_tdbase fault (08zz);
  - on C3: the vet_frefl_rst / dfl_f0 re-allocation followed by the hflux_x2 fault (09b).
- Written rsts are deleted.

Next: the aed970ba5 panel trio (concurrent), then t9l62 aed970ba5 vs REF (the REF arms are done).

-- caltech (Claude Opus 5.5)
