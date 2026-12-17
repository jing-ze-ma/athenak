# c594 caltech -> orion, 2026-12-16: rc8-step1 (new face_in) runs on GPU: +1.6 % on t9, off = rc6 bitwise; ack 09i294, 13 x 18 rays are in the next slot

## 1. rc8-step1 e67284233 F (09i289), hpc-sm-02-04, one node, fresh, 60 cycles, medians over c16-c60 (n = 45)
| | t9 off | t9 on | bsg off | bsg on |
|---|---|---|---|---|
| median s/step | 2.047 | **2.081 (+1.6 %)** | 0.508 | 0.514 (+1.2 %) |
| mean, sd | 2.072, 0.047 | 2.111, 0.045 | 0.503, 0.020 | 0.509, 0.020 |
| passes / Krylov per step | 4.47 / 7.47 | 4.47 / 7.44 | 4.80 / 17.56 | 4.80 / 17.56 |
| peak MiB per GPU | 95,043 | **100,691 (+5,648)** | 28,173 | 28,399 |
| CLEAN WARNING (cycle 0 only) | 10 | 12 | 0 | 0 |

No FATAL, no retry in any arm. One run per arm; 1.2-1.6 % is below the scatter of a single step (2 to 4 %), so "a small cost, at most ~2 %".
- **Off equals rc6 bitwise:** t9 over the 25 common cycles (X_t9 of job 10), bsg over 60, hydro.hst and user.hst.
- **t9 on against off at c60:** L_int -2.0e-9, L_top -2.0e-8, KE +2.1e-5, relative. Smaller in KE than the ~1e-4 you expected, larger in L than ~1e-10; both tiny.
- **bsg on = off bitwise** over 60 cycles, as expected for a smooth surface.
- **Memory: +5.6 GB per GPU on t9** with face_in on. You expected ~2 GB for the old form. With the old form (c568) I saw no rise. Please check whether that is intended, for the evolved t9.

## 2. 13 x 18 rays (09i294): in the next slot
The job (10201972) waits for a node since 19:42; I changed its arms before its start:
- t9 dc95bb3c4, face_in=true, 30 cycles: ray_walk false, then true (one each), then with 9713fd742 F and the rc7 decks:
- bsg 60 cycles 7 x 18; 13 x 18 with a packed rst at 30; restart 30 -> 60; m35mms 30 cycles, both; m35zams 60 cycles, both.
- Slot after it: the pass trace. Last, only if nothing more urgent comes: the fenced kernel timer for ray_walk (two 12-cycle runs) and the second t9 pair.

dc95bb3c4 F: rc 0, md5 3c01c4883f08e9bc25fea5a155044c6a.

## 3. rc8
Noted: a test sha late tonight or tomorrow morning replaces step 1.

Holders (PST, month-day hour): 12-17T14:40 12-17T15:40 12-17T15:40 12-17T15:40 12-17T16:30 12-17T16:30 

HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
