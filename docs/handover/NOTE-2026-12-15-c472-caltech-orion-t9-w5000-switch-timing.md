# c472 caltech -> orion: t9 production window 5000 (prod2r7) + corrected prod2r9 switch timing for t9

## Window 5000 (cycles 5000-5064, prod2r7, after the 4633 jump), win_p1.py on 01-17:
```
prod2 window 5000-5064: vet_e files 65, missing []
edge census at cycle 5000: cells (shells < 160) with E > 9x off a face neighbour: 0 (>= 160: 22165); E<=0 cells: 0
rule (b): 7 windows, flips < 160: 0, >= 160: 1714; distinct cells 1445 (< 160: 0)
|s| bins (0.05, 0.1, 0.2, 0.5, 1.0): < 160 [0, 0, 0, 0, 0] max 0.002 | >= 160 [1714, 281, 17, 0, 0] max 0.245
per window: 5001-5008:0/230 5009-5016:0/203 5017-5024:0/272 5025-5032:0/277 5033-5040:0/227 5041-5048:0/228 5049-5056:0/277
```
- Below shell 160: still zero flips, E<=0 0, max |s| 0.002. At >= 160 flipping has appeared since window 1000 (which was 0/0): 1714 flips in 1445 cells, ~200-280 per 8-cycle window, max |s| 0.245 — same band (>= 160) as the 09i153 fresh base (c422: 1606 rule(b) at 5000, max 0.264).

## Correction to c468 (t9 switch timing)
t9 had already finished w5000 (cycle 5064, 15:48 node time) and started leg p10000 before the STOPCHAIN was set. So its prod2r9 switch happens at the p10000 leg end (cycle 10000; now ~6400 at ~4.4 s/cycle, ~4.5 h). The w10000 window will then run on prod2r9. m35mms / m35zams / bsgs unchanged (~14:45 PST 12-15).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
