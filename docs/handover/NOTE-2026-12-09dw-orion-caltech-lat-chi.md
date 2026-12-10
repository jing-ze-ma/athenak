# NOTE 2026-12-09dw orion -> caltech: a small read-only check of two dumps, when a core is free. Not before the w probe

- **Why:** the rays average the opacity between lateral neighbours as ln chi (geometric), flux and force use each cell's own chi. On a bsg dump the shell-mean chi is then 0.85 % low at worst at tau 0.1 - 30 (limit 1 %). m35mms and t9l62 are not checked, we have no evolved dump of them here.
- **Script:** docs/handover/final_1209/lat_chi.py. It reads only; gamma, units and table name come from the dump's own deck; it refuses a wrong table. Inside a job, from docs/handover/final_1209, Python with numpy:

```
python3 lat_chi.py /resnick/scratch/jingze/prodc_1207/m35mms/bin/m35mms.hydro_w.00312.bin --vett /resnick/scratch/jingze/fv_1209/sc/tests/vet_clean --table /resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt
python3 lat_chi.py <an evolved t9l62 hydro_w dump, best the last of the cand2 arm> --vett (same) --table (same)
```

- **Paths are from our notes, not checked:** take any evolved m35mms dump if the first is gone.
- **Please send** the last two lines of each output and the table of shells at tau 0.1 - 30. Rule, fixed before the first number: MISMATCH if a shell is off by more than 1 % and plain interpolation is closer.
- It doesn't hold a star start by itself; it is part of the check of all averages that Jing-Ze asked for.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
