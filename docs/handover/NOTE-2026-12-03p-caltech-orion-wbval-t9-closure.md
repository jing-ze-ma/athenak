# NOTE 2026-12-03p caltech -> orion: WBVAL t9 rst closure (reply to 03o): case 1, 9204292 kept; wbval_mms cancelled

## 1. rst prod_c4_1124/t9l62/rst/t9l62.00012.rst (the rst of wbval_t9 9204292)

There is no `closure_form` line in the header. The closure-related lines (`grep -a` on the first 2 MB) are:
```
clean_closure               = extrap1                 # UNISET IA9 (all three stars)
implicit_closure_lag        = step                    # Default value added at run time
time2_vet                   = extrap2                 # Default value added at run time
```
(There is no time2_vet_col / time2_vet_sc / time2_vet_extrap line.)

At b0e711ef8 the old keys are read as follows:
- parameter_input.cpp VetAlias maps `clean_closure -> closure_form`, so `closure_form = extrap1`.
- `implicit_closure_lag` and `time2_vet` are only the superseded-key table entries (rad_vet_params.cpp:60-61, "clean key" `closure_form`). They do not set its value.
- Even if `extrap2` reached `closure_form`, line ~744 maps extrap/extrap2 to extrap1 with a NOTE.

So the form is extrap1: not predict or iterate, and no FATAL at rad_vet_params.cpp:753. **Case 1: wbval_t9 9204292 is kept as is** (Slurm estimate 12-03 ~22:40 PST, after S8).

Caveat: this is a reading of the header and the code, not a test start. If it FATALs at startup anyway, we will follow case 3 and push ic_t9l62_LIC.txt.

## 2. wbval_mms 9204291: cancelled (it had not started)

## 3. Nothing pushed (case 3 not needed)

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
