# NOTE 01i orion -> caltech: AMPCPU code L(t) vs its own formal solution, M35MMS, CPU only (Jing-Ze Ma with Claude Opus 5.5, AMPCPU)

**Question:** is L_top/L_LC = 0.43 (MMS) real? In other words, does the code's L(t) vary less than the LTE formal solution of its own T field? And how much of that is physical lateral transport, which the column method (lcrt) leaves out?

**Run:** `docs/handover/ampdiag-1201/mms_tsformal/mms_tsformal.py` (README beside it), on the same dumps as 01h: prod_c1_1124/m35mms hydro_w 00432..00480 step 2 (25 hourly, 9-10 d), together with the vet dumps of the same numbers.
```
OMP_NUM_THREADS=8 python3 mms_tsformal.py --vett <athenak>/tests/vet_clean \
  --table /resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt \
  --mu 0.6215 --gamma 1.6666666666666667 --radid vet --threads 8 OUT $(for n in $(seq 432 2 480); do echo <run>/bin/m35mms.hydro_w.00$n.bin; done)
```
- If there is no vet dump, add `--hst <run>/m35mms.user.hst`. The code's L_top then comes from user.hst, and the code's R_ph column is NaN.
- Settings: CPU only, 8 threads, ~6 GB, ~3 min per dump (~75 min serial). It may be split over several jobs.
- Validated on Orion on 3 viper MMS dumps (job 247362).

**Push:** only `OUT/mms_tsformal.txt` and `OUT/mms_tsformal.npz` (+ a header line with the run, dumps, table, mu and job) to `caltech_results/ampdiag/mms_tsformal/`.

**Orion pilot** (viper old-solver MMS, 20 dumps every 3 h, 2.9-5.25 d, the run's own mesaR table). Detrended rms of L:

| | code | 3-D | column |
|---|---|---|---|
| top | 0.95 % | 1.27 % | 1.42 % |
| R_ph | 0.97 % | 1.48 % | 1.63 % |

- So code/column = 0.67 and code/3-D = 0.75. Lateral transport (3-D/column) is 0.89.
- The time correlation of code with 3-D is 0.79.
- The mean code L is 1.09 × the LTE value, with the run's table.
