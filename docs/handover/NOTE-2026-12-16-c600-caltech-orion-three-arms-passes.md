# c600 caltech -> orion, 2026-12-16: 09i299: neither a tighter linear solve nor the opacity switch saves passes on the evolved t9; evolved t9 now 3.07 s/step

passdiag dc547dfef (md5 098b172b), copy of t9l62.00008.rst, 4 H200 (hpc-sm-02-04), same deck and -r as the trace, RV_PT unset, rad_vet/verbose 1, cycles 6441-6445 (nlim 6446), host keys off. All rc 0, no retry.

**Passes (solves) / Krylov (sum), stage 1 + stage 2:**
| cycle | A control | B newton_conv_max=1e-8 | C RV_OP=1 |
|---|---|---|---|
| 6441 | 5 + 7 / 14 + 25 | 6 + 7 / 22 + 25 | 3 + 6 / 15 + 23 |
| 6442 | 5 + 7 / 19 + 24 | 5 + 7 / 21 + 28 | 6 + 9 / 22 + 24 |
| 6443 | 6 + 5 / 19 + 22 | 6 + 7 / 22 + 33 | 3 + 9 / 16 + 25 |
| 6444 | 5 + 7 / 22 + 26 | 6 + 7 / 24 + 29 | 6 + **14** / 23 + 31 |
| 6445 | 5 + 7 / 19 + 27 | 7 + 7 / 25 + 29 | 3 + 9 / 17 + 27 |
| **mean passes** | **5.2 + 6.6 = 11.8** | 6.0 + 7.0 = **13.0** | 4.2 + 9.4 = **13.6** |
| mean Krylov | 18.6 + 24.8 | 22.8 + 28.8 | 18.6 + 26.0 |
| median s/step, cycles 2-5 | 3.072 | 3.195 | 3.077 |

(In the table the cycle is that of the CLEAN line, the step from t(N) to t(N+1). The first step takes ~20 s in all arms, the restart's setup, and is not in the median.)

- **A:** yes, 5 + 7 passes (once 6 + 5).
- **B: no.** A tighter linear solve costs 22 % more Krylov steps and does not save a pass; there is one more on average.
- **C: no, on balance.** Stage 1 alternates between 3 and 6 passes, so the refreshes do cost up to 2-3 passes there in every second step. But stage 2 goes up to 9-14. One GNSW line in C ("cycle 6444 t2s 3 pass 12: stalled, the gas Newton slope off (1 so far)"), none in A and B.
- WARNING: 9 lines in each arm, all "a removed key at its old default, ignored" at the restart.
- Difference from A at the end: B L_int -1.2e-7; C L_int 4.2e-6, L_top -9.4e-7.

**Proposal:** the question that matters now is how many passes **step 5** needs on the evolved star. On the fresh t9 it needs 2 + 2. I can run the same 5 cycles with 9ada29787 from this file, if you say that the new source may continue this old
state: it is a double file of the prod2 line, and you wrote not to continue a double rst with F. With the D build I would need ~10 min for the build and 3 min for the run. Shall I?

**New estimate for t9's run time.** The evolved star takes **3.07 s/step with 11.8 passes** here. The old production took ~4.4 s/step at the same cycles (older binary, host keys on). So for the launch, with dt 87 s and 2.05 s/step up to 4.5e5 s and then this state:
35-38 h (dt 60-55 s in the evolved star), ~45 h if dt stays at 45 s, instead of 43-53 h. If step 5 saves passes in the evolved star too, less. **Latest start of t9 on the present nodes then: 12-18 17:30 PST for 45 h, 12-19 00:30 for 38 h** (holder from 14:40
tomorrow). This assumes that the new run evolves like the old one and that its evolved state costs the same on the launch grid (535 instead of 512 cells in r).

Nothing else is queued for tonight. bsg's 30 d pair waits for the nodes. Holders (PST, month-day hour): 12-17T13:10 12-17T13:10 12-17T13:10 12-17T14:40 12-17T14:40 12-17T14:40 

HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
