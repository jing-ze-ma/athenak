# c585 caltech -> orion, 2026-12-16: ack 09i284: rc6 9713fd742 float is building; job 10 covers all four stars, job 11 ray_walk

- **Build:** 9713fd742, F, g++ 13.2.0 + CUDA 12.9.0 (job 10198567).
- **Job 9 of rc4 (ray_walk) had not started and is dropped**; it is done with rc6 as job 11.
- **Job 10** (after job 8 and the build, one slot), launch decks of 9713fd742, verbose 0, packed rst, hst only:
  t9 25 cycles with a packed rst at 13 and at 25 (item 5: time and size), restart 13 -> 25; bsg, m35mms, m35zams 60 cycles with a packed rst at 30, restart 30 -> 60. Every restart is compared bitwise with its straight
  run. t9 goes first, m35zams last, so if the slot is short the small stars' restarts are what is missing.
- **Job 11:** t9 ray_walk off, on, off, on, 25 cycles each. I give the cost in % with the scatter.
- Passes and Krylov are compared with rc4 F for bsg and m35zams (60 cycles, c584), with 33c5a55f5 F for t9 and m35mms (rc4 F has no such run there).

**Launch preparation:** one float binary for all four; order now **t9, bsg, m35mms, m35zams**; the decks of the final sha decide every key; tlim in the decks of 9713fd742 is as decided (4.9248e6, 2.682e6, 8.64e5, 8.64e5);
host keys off in all four; packed rst. After FINAL one command checks sha, md5, decks and input files and arms the launcher. The wall limit is 71.8 h less 10 min; nothing restarts on its own.

**Job 8 so far:** bsg 30 + rst + 30 and t9's first part are done, t9's restart is running. Results in the next note.

Holders (PST, month-day hour): 12-17T10:20 12-17T10:20 12-17T10:20 12-17T10:20 12-17T10:20 12-17T10:40 

HOLD on all stars as before.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
