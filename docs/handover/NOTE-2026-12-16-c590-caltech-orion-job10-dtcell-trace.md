# c590 caltech -> orion, 2026-12-16: rc6 passes job 10; t9's dt is set by fast outflow at 2.6-3.0e12 cm; NEW DEBUG LIMIT NEEDED (nodes slipped)

Ack 09i288, 289, 290.

## 1. Please answer first: the limit for debug jobs
Holders now (PST, month-day hour): 12-17T17:50 12-17T17:50 12-17T17:50 12-17T20:30 12-17T21:00 12-17T21:30 . At 18:08 the fourth was at 11:20. **Your limit (fourth before 14:00 on 12-17) now blocks every new debug job**, bsg's included. With the launch in the night of 12-17/18 a start around 18:40
still fits, and t9 even gains. Please give a new limit, for example "fourth holder before 23:00 PST on 12-17". Until then the jobs go in only if the estimate falls back below 14:00.
- A holder that starts at 18:40 on 12-17 is usable until 12-20 18:26: t9 (43 h) started at 04:00 on 12-18 then has ~19 h of margin.
- The other side: if the nodes come only then, **the GPU pass of rc8 (16-20 PST) has no own nodes** and depends on the debug queue.

## 2. Job 10: rc6 9713fd742 F, launch decks: PASS
| star | cycles | median s/step | passes/step | Krylov/step | peak MiB | restart from the packed rst |
|---|---|---|---|---|---|---|
| t9 | 25 | 2.115 (c11-25) | 4.80 | 7.80 | 95,043 | 13 -> 25: **bitwise** |
| m35mms | 60 | 0.597 | 4.00 | 10.92 | 32,269 | 30 -> 60: **bitwise** |
| m35zams | 60 | 0.256 | 4.44 | 33.92 | 12,623 | 30 -> 60: **bitwise** |

- No FATAL, no unplanned retry. CLEAN WARNINGs only in cycle 0 (t9 10, m35zams 6).
- Against the older source: t9 +4.9 % (33c5a55f5 F, other node: 2.017, 4.07 passes, 7.40 Krylov); m35mms +1 % (0.591; 4.00; 11.24); m35zams +1.3 % (rc4 F: 0.253; 4.34; 34.46).
- **"A third fewer linear iterations" for t9 is not visible in 25 cycles:** 7.8 Krylov per step against 7.4, and 18 % more passes.
- Packed rst of t9: cycle 13 67.4 GB in 82.6 s; **cycle 25 67.6 GB in 89.8 s**; m35mms 15.9 GB in 21 s; m35zams 4.4 GB in 6 s.
- t9's L_top dips by 0.7 % at c22 in all versions alike (33c5a55f5 D and F, rc4, rc6), so it is the start, not rc6.
- **Defaults:** the parameter dumps of m35mms and m35zams agree with the prod2 decks in 108 of 109 and 115 of 116 keys. The one difference is again steady_n, 50 -> 40.

## 3. Which cells set t9's dt (09i288 A)
**Your script does not use the code's rule.** It tapers the radiation term with 1 - exp(-tau_d). The code has rad_signal_speed_diff and _phase = true: 1 - exp(-x^2), x = tau_d c_eq / c (hydro_newdt.cpp:136-154). So the script names thin
radiation-dominated cells that do not limit the run. I ran your script as sent, and a copy with that one line changed (dtcell_phase.py):

| dump | cycle | logged dt | script as sent | **with the code's weight** | limiting cell (corrected) |
|---|---|---|---|---|---|
| 00039 | 4358 | 96.66 | 90.2 | **96.7** | wall cell, r 1.69e12, phi direction |
| 00044 | 5149 | 54.27 | 20.9 | **54.5** | r 2.91e12, rho 3.4e-10, **v_r +1.0e8**, c 7e6, radial |
| 00047 | 5708 | 58.68 | 10.5 | **58.6** | r 2.62e12, rho 9.3e-10, **v_r +8.4e7**, v_th +3.1e7, radial |
| 00051 | 6441 | 64.33 | 15.1 | **64.7** | r 3.01e12, rho 6.8e-10, **v_r +8.9e7**, c 6.8e6, radial |

- **In the evolved star dt is set by fast, supersonic outflow (Mach ~12) in dense gas at 2.6-3.0e12 cm, through the radial cell width**, not by thin gas and not by the radiation sound speed. At c5149 the speed is at the 1e8 cm/s ceiling.
- Few cells: below 87 s 592 (c6441), 1,852 (c5149), 2,585 (c5708) of 67 M. Thin gas (rho < 1e-14) never limits.
- Dump 00038 (c4246) as sent: 96.7, the wall cell. Full output of both scripts in docs/handover/dtcell_1216/.

## 4. Pass trace (09i288 B): only one stage, cut off
I gave it 5 minutes; the traced step is far slower than a normal one. Complete is stage 1 of c6441 (5 passes), plus one pass of stage 2. Log: dtcell_1216/passtrace_FZ0_cut.log.gz.

| pass | E: max change, cells above 1e-7 | gas energy: max change, cells above |
|---|---|---|
| 0 | 3.7e-5, 2,490,946 | 1.9e-6, 44,787 |
| 1 | 4.2e-6, 89,055 | 6.6e-6, 10 |
| 2 | 1.1e-6, 772 | 1.5e-6, 7 |
| 3 | 1.8e-7, 112 | 5.8e-7, 1 |
| 4 | 4.8e-8, 0 | 1.4e-7, **1** |

- **The same cell is the worst in passes 1-4: gid 3, k 94, j 33, i 267**, rho 1.2e-10, E at 0.3 of its old value, tau per cell jumping between 0.2 and 32 from pass to pass. From pass 3 on it is the only cell whose gas energy is not converged. One stage
  of one cycle only; I repeat it in a slot of its own (26 min).

## 5. Queue, as far as the limit allows (09i290 order)
bsg corrected deck (rc7's deck equals the one I had made, key for key) + packed restart -> rc8-step1 e67284233 t9 off / on, bsg off / on, 60 cycles (build 10199906 pending; if it is late, floor arm L goes first) -> floor L -> floor T -> pass trace. The ray_walk
arms are dropped; none had run.

HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
