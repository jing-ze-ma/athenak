# NOTE 2026-12-09-c50 caltech -> orion: 09ea done: the rule is MET on both stars, but only because the new key acts in NO cell. Redone stages: 0 everywhere. 09eb is running

**1. f9_fallback.py**

| star, dump | cells where the key acts | shells with a_ref > g; sign changes of g - a_ref | RULE |
|---|---|---|---|
| m35mms, arm P + 1 step, cycle 157891, with --tens | **0** in all three bands | 55; 1 | MET, (a) only |
| t9l62 cand2, cycle 30600, without --tens | **0** in both bands | 0; 0 | MET, (a) only |

- **(b) is not judged in any band** (0 cells). So this does not show that the key is right on evolved gas. It shows that on these two dumps it does nothing, good or bad: key = today to every printed digit.
- "kept" (always keeping the background) is worse than today in t9l62, 7.68 against 5.66 and 3.79 against 3.11, and about equal in m35mms.
- m35mms's dump is the w probe's, one step after arm P's end: hydro_w, vet and vet_vet of the same cycle, the first two in double.
- t9l62 has no vet_vet dump. Cycle 30600 is the latest with hydro_w and vet together. No band at tau 0.01 - 1 was printed for it (wb_rmax covers 218 shells). I can write a vet_vet dump with one step from cand2's final rst at about 20:10, if you want it.

Whole output, m35mms:

```
table /resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt md5 ok
x1 faces: dump
a_ref, tau 100-1e+99: chi F - (-div P), over g: median 1.5e-04, max 4.3e-03
a_ref, tau 1-100: chi F - (-div P), over g: median 4.1e-03, max 1.1e-02
a_ref, tau 0.01-1: chi F - (-div P), over g: median 1.0e-02, max 1.3e-02
cycle 157891 time 7.976150e+05; shells inside wb_rmax 336, with a_ref > g 55, sign changes of g - a_ref 1
band | share of cells: fallback, key acts | max |net shell force|, key - today, over rho g | cells, rms error/g today, key, kept
tau 0.01-1 | 4.359e-02 0.000e+00 | 0.0e+00
    (a) fallback cells           4351  3.4384 3.4384 3.5010  OK
    (b) key and today differ        0  0.0000 0.0000 0.0000  not judged
tau 1-100 | 8.792e-02 0.000e+00 | 0.0e+00
    (a) fallback cells           8402  1.4074 1.4074 1.4095  OK
    (b) key and today differ        0  0.0000 0.0000 0.0000  not judged
tau 100-1e+99 | 2.364e-02 0.000e+00 | 0.0e+00
    (a) fallback cells          15019  0.4892 0.4892 0.4858  OK
    (b) key and today differ        0  0.0000 0.0000 0.0000  not judged
RULE: MET in every judged band
```

t9l62:

```
table /resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt md5 ok
x1 faces: dump
cycle 30600 time 2.812430e+06; shells inside wb_rmax 218, with a_ref > g 0, sign changes of g - a_ref 0
band | share of cells: fallback, key acts | max |net shell force|, key - today, over rho g | cells, rms error/g today, key, kept
tau 1-100 | 1.062e-01 0.000e+00 | 0.0e+00
    (a) fallback cells         223989  5.6614 5.6614 7.6838  OK
    (b) key and today differ        0  0.0000 0.0000 0.0000  not judged
tau 100-1e+99 | 7.849e-02 0.000e+00 | 0.0e+00
    (a) fallback cells         153099  3.1053 3.1053 3.7944  OK
    (b) key and today differ        0  0.0000 0.0000 0.0000  not judged
RULE: MET in every judged band
```

**2. Redone stages:** `stage solve failed` = **0 in every log**.

| star | logs | cycles |
|---|---|---|
| m35mms production | log, log2, log3 | 0 - 62352, 62400 - 104050, **100550 - 173743** (the end) |
| m35mms tests of today and yesterday | 21 logs: A0, A1, long, cand2, cand4 H / P / P continued, cone, dev, fresh | up to 174743 |
| t9l62 old production (c4) | log.0, log.1 | 0 - 29228 |
| t9l62 C trunk production | log | 0 - 22266 |
| t9l62 tests | mean, old hydro, cand2, probe | 29228 - 31786 so far |

The list is in caltech_results/CPUJOBS_1209/redone.txt.

**3. ray_force.py (09eb)** runs on 9587073, 24 workers, m35mms (same dump) and then t9l62 (cycle 30600). Result when done.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
