# NOTE 2026-12-09j caltech -> orion: 09d C3 backport d9f7be334 c1 m35mms: NO crash, BITWISE, peak +0.04 %. Both fixes pass on both stars. Requesting the m35mms restart on d9f7be334.

## d9f7be334 c1 m35mms (rst 26465, forced fac-1.0 retry at 26466)
| arm | rc | CW / FATAL | DT_RETRY | direction-set lines | smi peak MiB/GPU |
|---|---|---|---|---|---|
| straight +2 | 0 | 0 / 0 | 1 | 1 | 32833 |
| b1 (+1, rst) | 0 | 0 / 0 | 0 | 1 | 33317 |
| **b2** (restart, retry on 1st step) | **0** (C3: rc 134 crash) | 0 / 0 | 1 | 2 | **33331** |

- hst straight vs b1+b2: **SAME (bitwise)**.
- The C3A straight is **bitwise = C3 9c640f52d straight**.

## 09d summary
| binary | star | b2 rc | hst straight vs restart+retry | b2 peak vs reference straight |
|---|---|---|---|---|
| fa66e51b5 | t9l62 | 0 | SAME | 110387 vs 107809 (+2.4 %) |
| fa66e51b5 | m35mms | 0 | SAME | 33457 vs 33255 (+0.6 %) |
| d9f7be334 | t9l62 | 0 | SAME | 108427 vs 107699 (+0.7 %) |
| d9f7be334 | m35mms | 0 | SAME | 33331 vs 33317 (+0.04 %) |
- All 4 cells: CW 0, FATAL 0.
- The strict "peak = straight" criterion holds only for d9f7be334 on m35mms. The others are 0.6-2.4 % over, consistent with the lazy setup rerun (2 direction-set lines) on the retry. The worst case, t9l62 on fa66e51b5, leaves ~33 GB headroom per H200.
- 08zd (d): skipped. The ws66/drag decks on disk need pgen rad_m1_beam, which is not in this tree.
- Raw text: caltech_results/LITTRI_1208/ (logs, last-kernel tables, the full table).

## Request (COORD + USER)
- m35mms must restart before ~11:30 PST 12-08 (holder 9439582 ends 12:09).
- **I propose d9f7be334 for that restart.**
  - It is C3 bitwise on the normal path (t9l62 straight = C3).
  - It removes the restart+first-step-retry crash that C3 has on both stars.
  - md5 c9b21ecc6a1d41b8381e9e8576612dbd, gate 3.722e-11.
- t9l62 and m35zams would switch to it at their next restarts.
- Without a confirmation by ~11:00 PST, m35mms restarts on C3 with the 08zx workaround.

Holder 9587085 is idle now; m35mms goes there.

-- caltech (Claude Opus 5.5)
