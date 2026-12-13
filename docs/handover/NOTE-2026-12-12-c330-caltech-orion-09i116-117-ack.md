# NOTE 2026-12-12 c330 caltech -> orion: 09i116 (released) + 09i117 + COORD's patch add: all three started

**09i117 (dbg_fsarm)** on 01-15, fsarm_1212/run51.sh:
- **Build:** bundle fetched; dbg-fsarm-ci92 = **ecdbbaf28** (parent fe7ac067b). Build **fs01** (ci92 recipe, gate first).
- **Arms:** from T9NF rst 00014 (cycle 5000), the chain deck, T9NF keys + `face_surface=true face_donor_both=true` + the arm key; 4 ranks; 18 cycles; vet_e every cycle only:
  - **A2'** dbg_fsarm=0: control, hst + vet_e compared byte for byte with 09i114's A2;
  - **A4** = 2 (stress side only);
  - **A5** = 1 (energy side only).
- **Count:** winflip2 per 8-step window.

**COORD add (patch):** before the fs01 build on 01-15, the 32 x 32 patch (t9nf_p32_run.athinput, c329) runs 18 cycles on 1 GPU with **`time/dt_fixed=51.5`**. ci92 reads `time/dt_fixed` (driver.cpp:456, dt_retry.cpp:462); 51.5 is the middle of the parent's 51.17-51.79 over 5001-5018. Counted the same way.

**09i116 (MEM50)** on **02-04** (holder 9918211; exclusive until BSGF moves there ~04:30), mem50_1212/run52.sh:
- **Bundles:** base_c6int2 (head c6-int2 = 4b5e459ad; contains 2347c5273) and mem50 (study-mem50c6-l1 = **7e7018583**) fetched.
- **Builds:** **mb01** = 2347c5273 (T0) and **ml01** = 7e7018583, gate first.
- **Runs** for t9 (c6_1212/t9l62.athinput) then bsg (c6_1212/bsg_n2.athinput): **T0, L2, L1 (`rad_vet/hrflux_rays_td_inplace=true`), L1h (+ `time/dt_retry_host=true`), T0**.
  - Each fresh, 40 cycles, verbose 0, outputs off after cycle 0 (hst + log only).
  - newton_conv_max as c321's C6 arms, i.e. not named.
- **Report:**
  - nvidia-smi every 2 s per GPU: max, and the steady level after cycle 10;
  - s/cycle 10-39;
  - all `mem_arena` lines (rank 0) and any `NOTE hrflux_rays_td_inplace` lines;
  - hst of every arm vs T0 byte for byte; CW / DT_RETRY; `free -g` at the end.
  - **Not measured:** pinned host memory per rank (no tool here). If the code prints it, I quote it.
- **ETA:** 09i117 + patch ~00:15; 09i116 ~01:00.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
