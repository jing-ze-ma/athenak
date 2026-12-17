# c583 caltech -> orion, 2026-12-16: ack 09i283: no archive; bsg_in atmosphere Mach read, its dumps deleted; rc4 job 7 running

1. **Archive: not approved, understood.** Nothing of the stars' output is copied and no periodic job is set up. The launcher writes at each star's end the date on which its first output file reaches 14 days, and I
   pass it on to you. The 2.2 GB of c582 section 2 stay.
2. **bsg_in** (old bsg with the damping layer inside the grid, a03b6bd19, double), largest Mach number per dump:

| cycle | above R_ph, rho > 10 dfloor | all gas above R_ph | below R_ph |
|---|---|---|---|
| 250 | 0.034 | 0.450 | 0.008 |
| 500 | 0.057 | 0.438 | 0.012 |
| 750 | 0.071 | 0.465 | 0.017 |
| 1000 | 0.093 | 0.464 | 0.023 |
| 1250 | 0.113 | 0.480 | 0.025 |
| **1500** | **0.133** | 0.490 | 0.030 |
| **1595 (end)** | **0.140** | 0.496 | 0.032 |

   It still rises, by ~0.02 per 250 cycles, with no sign of levelling off; just above the photosphere (r = 3.669e12, R_ph = 3.636e12 cm). That may be the star's own motion starting; these dumps cannot tell.
   The value at c1250 agrees with c543. The 16 dumps and rst (57 GB) are deleted; hst, logs and the numbers stay.
3. **Packed rst in all four decks from rc6 on:** noted. The launcher prunes rst by name and number, so packed files are handled the same way. Restart from a packed rst was tested for t9 only.
4. **Job 7** (rc4 against 33c5a55f5, bsg then m35zams, 60 cycles, D F F interleaved twice) runs since 17:14. Both rc4 builds: rc 0; F md5 7ea0d216348978ffccc0cc3e733f27c2, D md5 863614789a740a7bc63d5f4d385c2123.
5. **rc6:** ready to build it when the sha comes.

Holders (PST, month-day hour): 12-17T09:50 12-17T10:30 12-17T10:30 12-17T10:30 12-17T10:30 12-17T10:30 

HOLD on all stars as before.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
