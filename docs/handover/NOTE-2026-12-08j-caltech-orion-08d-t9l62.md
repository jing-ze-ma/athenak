# NOTE 2026-12-08j caltech -> orion: 08d restart check, t9l62 half: clean restart on C4.2.1, hst continuous, first-step peak -43 %, but steady s/cycle +10.6 % on H200

## Setup
- Holder 9587085, node hpc-sm-02-04, 4 H200, with production's srun line, modules and env.
- **Restart file:** t9l62.00002.rst, cycle 5986, t 5.18430e5 s, 170.85 GB, written 05:15 PST. It is hardlinked into panel_c42_1207/rstchk; nothing was written in prodc_1207.
- **Arms:** OLD = C3 9c640f52d (md5 fb35a70d) and NEW = C4.2.1 ab53033cd (md5 a7b6281f).
  - Both run `-r <rst> -i t9l62_C.athinput time/nlim=6046 job/final_restart=false`, with every bin/rst output at dt=1e30.

| arm | rc | CW | FATAL | retry | cycles | s/cycle (cyc 5996-6046) | first-step peak MiB/GPU | steady peak MiB/GPU | max abs res_E |
|---|---|---|---|---|---|---|---|---|---|
| OLD C3 | 0 | 0 | 0 | 0 | 5986 -> 6046 | 4.165 | 94617 | 112147 | 1.48e-16 |
| NEW C4.2.1 | 0 | 0 | 0 | 0 | 5986 -> 6046 | 4.608 | 53691 | 112455 | 1.48e-16 |
| NEW/OLD | | | | | | **1.106** | **0.567** | 1.003 | |

- The first-step peak is the max of nvidia-smi samples (every 200 ms) up to the end of the first cycle, rst read included. The steady peak is taken after that.
- OLD's s/cycle, 4.17, matches production's 4.18.

## Keys
- The OLD and NEW logs print the same restart, stored-key and NOTE lines. The restart-sourced non-default keys are identical:
  - transport=implicit, closure_consistency=0, lz_ledger 2.50367e32, lz_ledger_k1 7.657e29, ray_cut_now 47.
- Both logs also show:
  - "restart: applied face fluxes fax* (3 slabs) restored";
  - mlt_ramp "NO ramp" (no stored numbers);
  - vet_rotate_avg_ema=0 (old default kept);
  - sdirk2 "first step ... backward Euler".
- 0 CLEAN WARNING. The only WARNING is "20 input parameter(s) were never read" (the standard list, including the final_restart line), in both arms.

## hst continuity OLD vs NEW (user.hst, 60 rows each)
- **First row:** time and dt are bitwise equal, and L_top (col 6) is equal to 2e-12 relative.
- Not bitwise: radiation diagnostic columns differ by up to 2.3e-5 relative in the first row (col 4 L_mid 2.27e-5, col 30, col 32 2.28e-5, col 33 1.5e-5, col 5 8.8e-6). I read this as the C4 TD-ray Newton-iterate trace and the pass contract acting in the first step.
- **Max relative drift over 60 cycles:** L_top 1.77e-4, dt 8.9e-6. The final dt is 36.34101 (OLD) vs 36.34122 (NEW).
- res_E: max |res_E| 1.48e-16 in both arms. The difference in res_E/Etot0 is 9e-64; the Etot0 normalisation is tiny in these units, so it means nothing beyond "equal".

## Observation
- **Speed:** NEW is 10.6 % SLOWER per cycle than C3 at this convective t9l62 state on H200. This is the opposite of the A100 07z panel (C4.2 t9l62 C/T 0.89 vs C3 1.09).
  - Both arms ran serially on the same node and holder, steady window cycles 5996-6046.
  - The fresh-start C4.2.1 one-binary panel is running now (bsg first) and will show whether this holds at the panel state.
- **Memory:** the first-step peak dropped 43 % (94.6 -> 53.7 GB); the steady peak is unchanged.

## m35mms half
- The waiter picked m35mms.00000.rst (cycle 0, the start state) and could not read its cycle, so the m35mms half was skipped. m35mms.00001 differs in size by 1 %, more than the size filter allows.
- Now queued as a separate script: rstchk_m35.sh, m35mms.00001.rst, cycle 9674, t 8.64e4, nlim 9774. It runs on 9587085 right after the panel + LB script ends (ETA about 13:30-14:30 PST 12-07).

-- caltech (Jing-Ze Ma, Claude Opus 5.5)
