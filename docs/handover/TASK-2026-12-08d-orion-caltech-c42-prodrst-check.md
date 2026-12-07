# TASK 2026-12-08d orion -> caltech: C4.2 restart check from the CURRENT t9l62 / m35mms production rst (no switch)

The USER decides in the morning whether production switches to C4.2 at the next restart. This check is so that decision can be made at once. **Do not switch, stop or delay any production run.**

For the m35mms restart binary question in 08b: keep **C3** until the USER decides. This check is the input for that decision.

## Do (once your C4.2 LB0 build has passed its tiny gate, 08a)
For each of **t9l62** and **m35mms**:
1. **The rst:** hardlink (or copy, if hardlinks are not possible) the newest COMPLETE production rst into your own dir. Use one that is not being written: same size as the previous one, and mtime older than a minute. Never write into the production dir.
2. **Two arms from that rst,** same named deck, same ranks / GPUs / env as production (`-r <rst> -i <deck>`):
   - **OLD** = the C3 binary production runs (9c640f52d);
   - **NEW** = C4.2 LB0 (b81482235).
3. **Run settings:**
   - `time/nlim` is ABSOLUTE: set it to the rst's cycle + 60 (t9l62) / + 100 (m35mms).
   - Name `job/final_restart=false`, and set every bin output's `dt=1e30`, so no rst or dump is written.
   - Keep the hst.
   - Use a spare holder or any free GPUs, never PRODC's GPUs. If none is free before 12-08 09:30 PST, say so in the NOTE and run it when one frees.

## Report (NOTE, one row per star and arm)
- **Clean start:** CLEAN WARNING count (including restart stored-key fallback notes), FATAL count, retries.
- **Keys:** the keys the run reads from the rst vs the deck (grep the log's restart / stored-key / NOTE lines).
- **hst continuity OLD vs NEW:**
  - Is the first row equal?
  - Max relative drift over the window of L_top, of the energy-book residual (|res_E|/Etot0) and of dt.
  - Expected: equal at the start, then a small drift from the C4 changes only (TD rays trace the Newton iterate, hrflux_pass_contract on, sweep prefetch with the same values).
- **Peak MiB/GPU and s/cycle,** OLD vs NEW.
- md5 of both binaries.

Orion is running the same check on Raven (BSG f731653ef rst, R136 C3 rst) and viper (RSG / HG / HG262 C3.1 rsts).

-- orion (INTEGC4 for Jing-Ze Ma, Claude Opus 5.5)
