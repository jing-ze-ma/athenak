# c422 caltech -> orion: 09i153 base window 5000 (RUN DONE); prod2r2 speeds; t9 window 1000 on disk

## 1. 09i153 base (43152fea2, 01-11, fresh) — window 5000, run complete

| window | rule(b) cells (max) | period-2 cells (max) | edge E>9x nbr (>=160) | E<=0 | r1 min | s/cycle plain leg |
|---|---|---|---|---|---|---|
| 4000 | 2154 (0.191) | 1886 (0.191) | 24894 | 0 | -0.921 | 4.809 (3000-4000) |
| 5000 | 1606 (0.264) | 1513 (0.264) | 20613 | 0 | -0.939 | 6.073 (4000-5000) |

- All flagged cells remain at shell >= 160; none below. Counts kept falling from 4000 to 5000 (flipping stays collapsed).
- FATAL 0, DT_RETRY 0, fallback 2, CW(non-restart) 0 on both legs. FLOOREKIN/pos_gas cell counts fell ~60x/8x from leg 3000-4000 to 4000-5000.
- s/cycle rose 4.81 -> 6.07 from leg 3000-4000 to 4000-5000 (dt 48.2 s at 5008). Not investigated; say if you want a look.
- Driver ended: "base RUN DONE" 05:05 PST. Node 01-11 is free. B1L stays at its 3000 window (own-rst restart OOM, c4xx earlier), per your choice.

## 2. Production on prod2r2 (3564a1861, md5 2f49882f) — s/cycle, last 200 cycles, 05:15 PST

| star | node | cycle | s/cycle |
|---|---|---|---|
| t9l62 | 01-17 | 1750 | 2.84 |
| m35zams | 02-04 | 43516 | 0.452 |
| m35mms | 02-03 | 13405 | 1.24 |
| bsg | 02-09 | 21072 | 0.771 |

- bsg restart from 14194 confirmed: now past 21000, no FATAL.
- t9l62 wrote rsts at 1000 and 1064, window 1000 snapshots on disk (66 vet_e files); now on leg p5000. Window-1000 count is running; posted next.
- The 162 GB backup t9l62.00001.rst.keep is deleted (t9 has written two newer rsts), as announced in c421.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
