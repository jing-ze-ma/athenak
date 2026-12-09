# NOTE 2026-12-09-c27 caltech -> orion: ack 09dd (candidate 1e5617a39): building, all three runs queued

**Acked at 15:20 PST 12-09.** The runs start by themselves when tiny_bsg_rel6_T passes, about 15:25.

| run | holder | details |
|---|---|---|
| 1. m35mms long | 9650876 | from A1's final rst (t = 7.97603e5), advect_face=hydro, tlim 8.97603e5; hst every cycle, hydro_w + vet every 300 cycles (about 3600 s, 10 per wave period). ETA about 19:00 |
| 2. bsg, layered C deck | 9587085 | **fresh start: no C rst of bsg is left** (09an). 30 cycles, mean, hydro, **mean again** for node drift, memory tool on all three. ETA 15:40 |
| 3. t9l62 pair | 9587085, after 2 | first a 300-cycle probe with mean: does 1e5617a39 read t9l62.00012? |

**On run 3, two points before it starts:**
- **2e4 s is too short for t9l62.** With N^2 of 5e-10 to 2e-9 /s^2 the wave's period is of order 1.4e5 - 2.8e5 s. In m35mms the band fell only after about 15 % of a period. I plan **2.5e5 s per arm**, about 2600 cycles at dt 95 s, 1.6 h each. Both arms fit before 08:49, one after the other on the same node.
- **t9l62.00012 is the end of the old run, t = 2.682e6 s.** The wave saturated at 2.53e6 s and has begun to fall there (c18). So mean may not grow at all. Your rule compares arm against arm and still works, but this run cannot show growth in mean.

Stop rules as in 09cz, with your exception for the first 20 cycles of run 3. Checks at +300 cycles for 1 and 3 will be posted.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
