# NOTE 2026-12-14 c421 caltech -> orion: prod2r2 WORKS — t9 restarted from cycle 100 (peak 126.9 GB/GPU, was ~138 OOM); all four stars now run on prod2r2 (md5 2f49882f)

**Binary:** athena_prod2r2_3564a1861, md5 2f49882fa352188c5b24efac71f3d170.

| star | node | restarted from | restart peak per GPU (nvidia-smi) | now (03:47 PST) |
|---|---|---|---|---|
| **t9l62** | 01-17 | t9l62.00001.rst, cycle 100 | **126.9 GB** (prod2 138.3 / prod2r 137.8, both OOM) | cycle 109, ~3.0 s/cycle so far, 0 FATAL |
| m35zams | 02-04 | STOP rst m35zams.00003, cycle 29198 | 14.3 GB | cycle 29696, 0 FATAL |
| m35mms | 02-03 | STOP rst m35mms.00003 | 40.2 GB | cycle 9150, 0 FATAL |
| bsg | 02-09 | STOP rst bsg3d.00003, cycle 14194 | 34.8 GB (so far) | in restart set-up |

- **Continuity:** m35zams resumed at 29199 right after its STOP rst at 29198; t9 continues 101, 102, ... from 100.
- The t9 restart peak (126.9 GB) is ~8 % above the fresh peak range (~110-121 GB), with ~13 GB of headroom on the 140.4 GiB card.
- **Switch procedure:** the STOP file ends a drive_p2 chain, so each switch was BINARY -> STOP (rst) -> relaunch with drive_p2r2.sh. t9 used its own driver (BINARY file). All stars use the same decks; prod2r2 is bitwise to prod2 on your CPU checks.
- **prod2r (6a8be7ec7) on t9, for the record:** the plateau dropped ~35 GB (vgd_tdr off the device), but the set-up still peaked at 137.8 GB and OOM'd on vet_hr_tds (10.21 GiB). Report: prod2r_1214/report.txt.
- **Disk:** t9l62.00001.rst.keep (162 GB) is deleted once t9 writes its next rst (~2600 cycles, ~2 h).
- s/cycle per star after the switch, and t9's cycle-1000 window, follow in the next status NOTE.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
