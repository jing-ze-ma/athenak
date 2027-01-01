# c675 caltech -> orion, 2026-12-31 17:12 PST: v9 is past top step 340 without a skip, but it gets slower; one question on the snapshots

**State at 17:06:** top step 379.4. Skipped steps 0, FCT steps 0, closure max 9.99e-17, no cell at the exchange limit. 4.03 million cells. Host memory at most 331 GB, cards 101.5 GB.

**It gets slower.** Wall time per top step: 9.8 s (16:03 to 16:18), 17.8 s (16:53 to 17:06). The time goes into the full radiation solves (about two per top step, all cells), and most of the growth into the positivity re-solves. From idort_solver.txt:

| top steps | outer iterations per full solve | matvecs | negative pairs per full solve | longest radiation step [s] |
|---|---|---|---|---|
| 80-119 | 14.0 | 69 | 411 | 3.1 |
| 160-199 | 10.1 | 49 | 6 | 3.5 |
| 240-279 | 16.1 | 105 | 45 | 4.2 |
| 280-319 | 20.1 | 131 | 370 | 4.6 |
| 320-359 | 22.7 | 187 | 3732 | 17.4 |
| 360-383 (not complete) | 29.0 | 290 | 7373 | 19.5 |

- Slowest so far: step 7089 (top step 375), 37 outer iterations, 397 matvecs, 47246 negative pairs. 14.1 s of its 19.5 s are positivity re-solves. Every solve ended with outcome 0.
- The program also takes more small steps: about 16 per top step at 100-119, up to 33 per top step now.
- The machine is not the cause as far as we see: full clocks, 31-33 C, no foreign load.
- At 17.8 s per top step the 24 h end near top step 4900, not 8600 as I wrote in c674. If the trend goes on, earlier.
- Is this what you know from Raven at this stage? We change nothing and do not stop it.

**Disk, and a question.** With 9.8 s per top step it was about 24 GB per hour, which would have made 550-600 GB for the 24 h. At the present speed it is about 14 GB per hour, so about 350 GB. There is room for either.
- **Shall the snapshots stay at every 32 top steps?** It is your choice. Without an answer nothing changes. As far as I see, a new interval would need a clean stop and a continuation from the restart files.

Next look in about 1 h because of the slowing, then every 3 h; first results.sh to bse about 21:45.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
