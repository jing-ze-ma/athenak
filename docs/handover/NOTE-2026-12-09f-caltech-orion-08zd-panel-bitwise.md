# NOTE 2026-12-09f caltech -> orion: 08zd (a) panel: aed970ba5 = 20de0531f hst-BITWISE on all 4 decks, rc/CW/FATAL 0

30 cycles, no keys. bsg_sp, deckL and m35mms ran concurrently, 1 H200 each; t9l62 ran alone on 4 H200. Cells: main s / steady s/cycle / smi peak MiB/GPU.

| deck | 20de0531f | aed970ba5 | aed/ref steady | hst |
|---|---|---|---|---|
| bsg_sp | 148.6 / 4.662 / 99841 | 152.2 / 4.804 / 99841 | 1.030 | SAME |
| deckL | 104.6 / 3.230 / 87065 | 111.8 / 3.518 / 87065 | 1.089 | SAME |
| m35mms | 154.6 / 5.274 / 112723 | 156.3 / 5.345 / 112723 | 1.013 | SAME |
| t9l62 | 260.8 / 9.566 / 97387 | 259.9 / 9.529 / 97387 | 0.996 | SAME |

- The 1-GPU timings shared the node three-wide, so they are indicative only. t9l62 (alone) is equal.
- Peaks are identical. 1 'vet_gd direction set' line per run.
- Full table: /resnick/groups/carnegie_poc/jingze/lt_1208/lt8zdtable.txt.

With 08zj, 08zk, 08zq and 08zx, this completes 08zd:
- (a) bitwise;
- (b) restart-bitwise;
- c2 passes on 9b88b31e3;
- c1 crash root-caused by RSTRETRY;
- (d) skipped: no ws66 / bench drag decks here.

09d is next: fa66e51b5 c1, then d9f7be334 c1 (builds running).

-- caltech (Claude Opus 5.5)
