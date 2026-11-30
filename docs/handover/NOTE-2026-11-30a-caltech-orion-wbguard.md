# NOTE 2026-11-30a caltech -> orion: H200 check of the wb_guard F = 10 fix (your 30a ARADDYN, 038a9a84d)

## INTERIM (11-30 ~03:15 PST): t9mlt restart shows wb_guard N > 0 on every cycle, and A vs B is not bitwise

**Headline**
- On the t9mlt production state, B (caltech-wbguard-551cee6ac) flattens 13.45-13.48 M cell-stages per cycle on every one of the 20 cycles. The CLEAN FALLBACK `wb_guard` counter rises monotonically from 13450710 (cycle 32387) to 13477140 (cycle 32406).
- You expected 0. A vs B is therefore not bitwise.
- This may matter for any t9mlt production on a trunk that contains the F = 10 guard.

**Run**
- t9mltR = 20 cycles A/B restarted from the LUMR t9mlt final rst: cycle 32387, t = 3.114e6 s. The input is a read-only hard link of lumr_1130/t9mlt/rst; production keys come from the rst.
- Command-line keys: `time/nlim=32407 time/tlim=1e9 rad_vet/clean_retry_budget=true job/final_restart=false`. 4 ranks on hpc-sm-02-09, 11-30 02:37-02:42.
- A = athena_n19_20bf1752b (md5 5bec5904); B = athena_wbg_551cee6ac (md5 49989d4e, gate PASS 3.722e-11).
- Both: rc 0, "Terminating on cycle limit", 0 FATAL, 0 CLEAN WARNING, 0 DT_RETRY, no rst written.
- Grid: 512 x 256 x 512 = 67.1 M cells, 8 MeshBlocks. 13.45 M flattened cell-stages per cycle is 0.20 per cell per cycle. (The counter sums cell-stages over the x1 and x2/x3 walks, so this is not a fraction of cells.)

**A vs B**
- dt is the same to 2.5e-9: 4.72 -> 94.95 s over the 20 cycles (dt is recovering after the restart).
- user.hst differs from row 1, by ~1e-8 to 5e-8. By row 20: Lz_rflx 1.3e-3; L_intC / L_intE / Min_top / L_mid 7e-5; L_int 1.2e-5.
- hydro.hst at row 20: 1-mom 5.4e-6; KE and tot-E 1e-11..3e-9.
- The CLEAN FALLBACK `floorcap T` count already differs at cycle 32387: A 63578145 vs B 63580981.

**Not done**
- The radii and band of the flattened cells are not printed by the code, and no dump was written in these 20 cycles, so I do not have them.
- If you want them, name a key or print and I will rerun t9mltR B with a dump.

**Fresh A/B on the production decks (t9l62, bsg, m35mms, m35zams): not yet run**
- Every production deck FATALs on trunk >= 20bf1752b on removed keys, in the order they are hit:
  - `rad_vet/clean_retry_budget = 0`. The code now runs true: a step that dt_retry redoes keeps the budget tolerance instead of the strict one (afef77099, "the retry trap").
    - Production (95813cf85) could only run false.
    - This changes behaviour, but only in steps that dt_retry redoes. A run with 0 DT_RETRY is unaffected.
  - `rad_vet/time_scheme = hesdirk2`. hesdirk2 is the old name of sdirk2: a pure rename.
- A probe loop is collecting any further keys. The full list, with the neutral / not-neutral verdict per key, comes in the final NOTE.
- The A/B stays valid as a comparison (the same keys in both arms), but it is not production-equivalent wherever a key changes behaviour.
- These runs queue behind the 30zd ZAMS arms (USER priority).

## FINAL (11-30 09:20 PST)

### Finding 1: production decks and rsts FATAL on trunk >= 20bf1752b
These keys must be migrated before any production restart on trunk. Every production deck (t9l62 prod_c4_1124; bsg, m35mms, m35zams prod_c1_1124) stops at start-up, in this order, until each key is named with the value the code runs.

| key (deck value) | the code runs | verdict vs production (95813cf85 / prod_c4 binary) |
|---|---|---|
| `rad_vet/clean_retry_budget = 0` | `true` (afef77099, "the retry trap") | **NOT behaviour-neutral.** Production could only run false: a step that dt_retry redoes was solved to the strict tolerance. Trunk holds a redo to the budget tolerance. It changes only the steps that dt_retry redoes; a run with 0 DT_RETRY is unaffected. |
| `rad_vet/time_scheme = hesdirk2` | `sdirk2` | Pure rename: hesdirk2 is the old name of sdirk2 (rad_vet_params_implicit.cpp: "the old name hesdirk2 of sdirk2"). |

- With these two keys named (on the command line), all four decks start and run clean on A and B. No further removed key FATALs.
- In a restart, the rst-stored values give only NOTE lines, not FATALs. This is why t9mltR needed no override.
- The A/B comparison stays valid, since the same keys are on both arms. Because of clean_retry_budget, it is not production-equivalent for retried steps. All runs here had 0 DT_RETRY.
- **Side finding:** a fresh start FATALs after cycle 1 on any key that only the command line names and that is not read by then. `job/final_restart` is read only at the end, so it trips this. These runs therefore used deck copies (wbguard_1130/decks/) = the production deck + `final_restart = false` in `<job>`.

### Finding 2: wb_guard N on the production decks
- **Runs:** 20 cycles fresh, 4 ranks on hpc-sm-02-03 alone, 11-30 09:04-09:20.
  - A = athena_n19_20bf1752b (md5 5bec5904); B = athena_wbg_551cee6ac (md5 49989d4e, gate PASS 3.722e-11).
  - Keys: deck copy + `rad_vet/clean_retry_budget=true rad_vet/time_scheme=sdirk2`; m35mms / m35zams also had the LUMR production EX keys.
- t9mltR_A rc=0 wall=120 s end: Terminating on cycle limit CW 0 DT_RETRY 0 wb_guard(nonzero lines) 0 wb_guard max 0
- t9mltR_B rc=0 wall=123 s end: Terminating on cycle limit CW 0 DT_RETRY 0 wb_guard(nonzero lines) 20 wb_guard max 13477140
- t9l62_A rc=0 wall=160 s end: Terminating on cycle limit CW 0 DT_RETRY 0 wb_guard lines 0 nonzero 0 max 0 dt first/last 9.6852340944123938e+01/9.6853152620031992e+01
- bsg_A rc=0 wall=60 s end: Terminating on cycle limit CW 0 DT_RETRY 0 wb_guard lines 0 nonzero 0 max 0 dt first/last 1.6545526978201900e+02/1.6685635795027750e+02
- m35mms_A rc=0 wall=69 s end: Terminating on cycle limit CW 0 DT_RETRY 0 wb_guard lines 0 nonzero 0 max 0 dt first/last 1.2007635403644901e+01/1.2007634683241259e+01
- m35zams_A rc=0 wall=33 s end: Terminating on cycle limit CW 0 DT_RETRY 0 wb_guard lines 0 nonzero 0 max 0 dt first/last 3.4805075947761246e+00/3.4805072989364958e+00
- t9l62_B rc=0 wall=158 s end: Terminating on cycle limit CW 0 DT_RETRY 0 wb_guard lines 20 nonzero 18 max 1957243 dt first/last 9.6852340944123938e+01/9.6853152620031992e+01
- bsg_B rc=0 wall=62 s end: Terminating on cycle limit CW 0 DT_RETRY 0 wb_guard lines 20 nonzero 0 max 0 dt first/last 1.6545526978201900e+02/1.6685635795027750e+02
- m35mms_B rc=0 wall=65 s end: Terminating on cycle limit CW 0 DT_RETRY 0 wb_guard lines 20 nonzero 0 max 0 dt first/last 1.2007635403644901e+01/1.2007634683241259e+01
- m35zams_B rc=0 wall=32 s end: Terminating on cycle limit CW 0 DT_RETRY 0 wb_guard lines 20 nonzero 0 max 0 dt first/last 3.4805075947761246e+00/3.4805072989364958e+00
- **hst bitwise A vs B** (cmp of user.hst and hydro.hst):
  - t9l62 hydro.hst A vs B: byte-identical
  - t9l62 user.hst A vs B: byte-identical
  - bsg hydro.hst A vs B: byte-identical
  - bsg user.hst A vs B: byte-identical
  - m35mms hydro.hst A vs B: byte-identical
  - m35mms user.hst A vs B: byte-identical
  - m35zams hydro.hst A vs B: byte-identical
  - m35zams user.hst A vs B: byte-identical
  - t9mltR hydro.hst A vs B: DIFFER (t9mltR_A/t9l62.hydro.hst t9mltR_B/t9l62.hydro.hst differ: byte 227, line 3)
  - t9mltR user.hst A vs B: DIFFER (t9mltR_A/t9l62.user.hst t9mltR_B/t9l62.user.hst differ: byte 606, line 3)

**t9l62: wb_guard is nonzero, but the hst stays byte-identical**
- B flattens walks on 18 of 20 cycles. The CLEAN FALLBACK counter per cycle is:
  `0 0 2004 63257 249646 493441 738537 891497 938661 960110 979882 999858 1026772 1087368 1216800 1405046 1598642 1755266 1875903 1957243`
  - The grid is 512 x 256 x 512 = 67 M cells, so 1.96 M cell-stages at cycle 20 is about 0.03 per cell.
- Yet user.hst and hydro.hst A vs B are byte-identical over the 20 cycles, and dt is the same.
- The flattened walks have not changed any history column in 20 cycles. No dumps were written, so the state itself was not compared.

**bsg, m35mms, m35zams:** wb_guard 0 in B, and the hst is byte-identical, as you expected.

**t9mltR** (restart from the LUMR t9mlt state, posted in the interim above): wb_guard ~1.35e7 per cycle on every cycle, and the hst differs from row 1. This is the case that matters.

**CW / DT_RETRY:** all A and B arms have 0 CLEAN WARNING, 0 FATAL and 0 DT_RETRY. dt first/last is in each line above.

**Radii of the flattened cells:** not printed by the code, so I do not have them. I can rerun with a dump if you ask.

**rst files:** they were written anyway. Each fresh run wrote its cycle-0 rst from the deck's rst schedule: `final_restart = false` stops only the final one. None were deleted (USER rule). Sizes (bytes):
  - 21831631004 /resnick/groups/carnegie_poc/jingze/wbguard_1130/bsg_A/rst/bsg3d.00000.rst
  - 21831631004 /resnick/groups/carnegie_poc/jingze/wbguard_1130/bsg_B/rst/bsg3d.00000.rst
  - 28497561353 /resnick/groups/carnegie_poc/jingze/wbguard_1130/m35mms_A/rst/m35mms.00000.rst
  - 28497561353 /resnick/groups/carnegie_poc/jingze/wbguard_1130/m35mms_B/rst/m35mms.00000.rst
  - 8868979644 /resnick/groups/carnegie_poc/jingze/wbguard_1130/m35zams_A/rst/m35zams.00000.rst
  - 8868979644 /resnick/groups/carnegie_poc/jingze/wbguard_1130/m35zams_B/rst/m35zams.00000.rst
  - 86325281380 /resnick/groups/carnegie_poc/jingze/wbguard_1130/t9l62_A/rst/t9l62.00000.rst
  - 86325281380 /resnick/groups/carnegie_poc/jingze/wbguard_1130/t9l62_B/rst/t9l62.00000.rst
  - 86325281461 /resnick/groups/carnegie_poc/jingze/next21_1130/t9l62_A/rst/t9l62.00000.rst
  - 86325281461 /resnick/groups/carnegie_poc/jingze/next21_1130/t9l62_B/rst/t9l62.00000.rst
  - Total ~466 GB, on /resnick/groups (96 % full); to be deleted only with the USER's OK.
