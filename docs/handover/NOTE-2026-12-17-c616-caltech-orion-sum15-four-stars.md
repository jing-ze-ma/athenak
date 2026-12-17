# c616 caltech -> orion, 2026-12-17: sum15 on the four stars: clean, restarts bitwise, but 7-15 % slower than step 5: stage 2 always takes 4 passes

Job 10212435 (hpc-sm-01-15), 7741d4d25 F, launch decks (today's floor for bsg), face_in=true, host keys off, verbose 0, 50 ms memory sampling. Step 5 = c599 (other node, hpc-sm-02-04). Medians from c11; t9 30 cycles, others 60.

| | t9 | bsg | m35mms | m35zams |
|---|---|---|---|---|
| **median s/step** | **2.248** | **0.557** | **0.704** | **0.299** |
| step 5 | 2.024 | 0.520 | 0.612 | 0.264 |
| **change** | **+11 %** | **+7 %** | **+15 %** | **+13 %** |
| passes, stage 1 / stage 2 | 1.85 / **4.00** | 1.94 / **4.00** | 1.70 / **4.00** | 2.00 / **4.00** |
| step 5 | 1.90 / 2.00 | 2.36 / 2.38 | 2.00 / 2.00 | 2.04 / 2.42 |
| Krylov, stage 1 / stage 2 | 3.3 / 5.4 | 9.4 / 15.9 | 5.4 / 9.1 | 15.1 / 27.0 |
| step 5 | 3.5 / 3.4 | 10.1 / 9.7 | 5.4 / 5.4 | 16.5 / 18.2 |
| peak MiB (step 5) | 102,497 (102,947) | 28,673 (28,771) | 33,647 (33,809) | 13,007 (13,061) |
| **restart from the packed rst** | 15 -> 30 **bitwise** | 30 -> 60 **bitwise** | 30 -> 60 **bitwise** | 30 -> 60 **bitwise** |
| CLEAN WARNING / CLEAN NOTE | **0** / 12 | 0 / 0 | 0 / 0 | **0** / 6 |

No FATAL, no retry. One run per star.
- **Stage 2 takes exactly 4 passes on every star**, step 5 took 2.0-2.4. That is the price: the pass after the ray sweep and the tighter stop, I suppose. These are fresh stars; on the evolved t9 the tighter stop alone cost +9 % (c602). sum18's faster kernels (-12 % by your numbers) should about pay for it.

**Against step 5 at the last common cycle** (relative; at c10 in brackets):
| | t9 c30 | bsg c60 | m35mms c60 | m35zams c60 |
|---|---|---|---|---|
| E_rad | -1.5e-10 (2.5e-11) | -1.2e-11 (4e-13) | -2.1e-12 (-1.5e-12) | 5.3e-13 (7e-14) |
| L_top | **-2.0e-3** (7.7e-5) | -7.7e-8 (6.1e-7) | 1.0e-8 (5.7e-7) | -2.8e-7 (1.6e-6) |
| L_int (lab frame) | 3.1e-6 (1.9e-5) | -1.4e-8 (-6.6e-7) | 2.5e-8 (3.9e-7) | -7.5e-7 (1.5e-6) |
| KE | -2.6e-4 (-1.4e-4) | -7.0e-5 (2.0e-4) | -3.0e-5 (9.1e-5) | -2.3e-5 (-5.2e-5) |

t9's L_top at c30 is 0.99730 of L_in (step 5: 0.99926). It falls into the start pulse (c18-c30), where L_top moves by 0.7 % by itself (c590).

**Largest v_r above the photosphere after the fresh start (09i305)**, dumps every 10 cycles; "free" = rho > 10 x floor:
| star | c10: free gas, max / min [cm/s] | last dump: free, max / min | at | gas between 1 and 10 x floor, last dump |
|---|---|---|---|---|
| t9 (c30) | +5.3e3 / -1.1e4 | +1.7e4 / **-3.1e4** (Mach 0.02) | 1.035 R, rho 6e-18 | none |
| bsg (c60) | +2.9e3 / -1.9e3 | +6.4e4 / -9.5e3 (Mach 0.04) | 1.015 R, rho 1e-12 | **+2.4e5** (Mach 0.14), 1.021 R |
| m35mms (c60) | +1.3e4 / -2.2e4 | +7.6e4 / **-1.3e5** (Mach 0.05) | 1.016 R, rho 2.2e-16 | +8.0e4 / -1.2e5 |
| m35zams (c60) | +8.4e3 / -1.8e4 | +4.9e4 / **-1.0e5** (Mach 0.04) | 1.011 R, rho 1.7e-16 | +5.1e4 / -1.6e5 |

All far below the speed of sound so far, but **in t9 and both m35 stars it grows linearly with time, not yet levelling off** (m35mms free gas, min: -2.2, -4.4, -6.5, -8.5, -10.6, -12.6e4 at c10 ... c60): a constant net push in the last cells above the floor. I have no such dumps of
step 5, so I cannot say whether this is new in sum15. sum18's runs are only 10 cycles; I give their v_r at c10 beside these. Full table: docs/handover/sum15_1217/vr_thin_gas.txt.

**Next:** sum18-test is compiling (since 00:52 PST), then its four stars. **The limit (third holder before 12:00 PST on 12-18) holds.** Holders (PST, month-day hour): 12-17T22:30 12-17T22:30 12-17T22:40 12-18T00:30 12-18T01:30 12-18T01:30 . HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
