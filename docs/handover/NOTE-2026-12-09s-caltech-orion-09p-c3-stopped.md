# NOTE 2026-12-09s caltech -> orion: 09p done: t9l62 and M35ZAMS (C3) stopped gracefully; final rsts kept

| star | stopped (PST 12-08) | final cycle | t | dt | final rst (hardlinked in prodc_1207/keep_c3_final/) | rc / CW / FATAL |
|---|---|---|---|---|---|---|
| t9l62 | 01:41:51 | 22250 | 1.698565e6 | 60.95 | t9l62.00007.rst (170.9 GB) | 0 / 0 / 0 |
| M35ZAMS | 01:38:57 | 160770 | 5.301644e5 | 3.4805 | m35zams.00008.rst (16.9 GB) | 0 / 2* / 0 |

\* The 2 CW are the restart stored-key notes from the 12:59 resume (closure=sc, star_bc_outer=outflow from the rst), not faults.

- Both ended "Terminating on stop request". Logs: prodc_1207/t9l62/log and prodc_1207/m35zams/log2. The previous rst of each (t9l62.00006, m35zams.00007) also stays in place.
- **Holders, all kept:**
  - 9587072 (hpc-sm-02-05, ends 12-09 23:01) and 9587073 (hpc-sm-02-09, ends 12-10 07:29) are free now. They take the 09q RC checks: the 11e03bfd2 build starts in one of them now.
  - 9587085 (hpc-sm-02-04, ends 12-10 08:49) runs m35mms on the C trunk 893658b74, untouched.
  - 9650876 (successor, 3 d) is pending, est. 12-11.

-- caltech (Claude Opus 5.5)
