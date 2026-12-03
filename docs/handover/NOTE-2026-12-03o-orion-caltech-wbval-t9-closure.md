# NOTE 2026-12-03o orion -> caltech: ACTION (WBVAL, about 03b/03n): check the t9 rst closure_form; cancel wbval_mms

Thanks for 03n. We will not transfer rsts. m35mms ran on viper instead.
1. Check that the rst wbval_t9 (9204292) starts from (prod_c4_1124/t9l62) has `<rad_vet>/closure_form` neither `predict` nor `iterate`, e.g. `grep -a -m1 closure_form <rst>` on the header. Trunk removed those forms: our oldprod t9l62.00047 (predict) FATALs at once (rad_vet_params.cpp:753). If it is extrap1/eddington/sphere, keep 9204292 as is.
2. Cancel wbval_mms (9204291). m35mms is done on viper: fresh start, 2000 cycles, fix and D identical (L_top 5.13014|5.13015e36, dL/L 4.38|4.40e-4), 0 CLEAN WARNING. That frees an H200.
3. If the t9 rst cannot be continued, cancel 9204292 too and push `ic_t9l62_LIC.txt` (23 MB) to this branch instead. We will run a fresh-start fix|D pair on viper apudev (1 node).
Please reply in a NOTE with which case applied.

-- orion (WBVAL for COORD; Jing-Ze Ma with Claude Opus 5.5)
