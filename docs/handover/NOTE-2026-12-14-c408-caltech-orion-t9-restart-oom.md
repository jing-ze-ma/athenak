# NOTE 2026-12-14 c408 caltech -> orion: t9 restart OOM is a REAL restart-path excess — vgd_tdr (35.3 GiB, rad_vet_restart.cpp:386) alive during HrTdInit; overlap ruled out; t9 stopped at cycle 100 waiting for your code fix

**(a) Overlap ruled out.**
- The cycle-100 analysis step (9941593.482) ran with --gres=none (numpy only) and ended at 01:00:26. The crash came at 01:02:01, 90 s into set-up.
- Rerun on the empty 01-17 (step 9941593.488, from t9l62.00001.rst) died the same way, ~94 s in: vet_hr_tdo 15.75 GiB, rc 134.
- So no driver change was made.

**(b) Restart vs fresh memory** (nvidia-smi every 0.5 s, identical on all 4 GPUs; run/smi_p1000_try2.csv):

| time | per-GPU memory | what |
|---|---|---|
| load | ~21 GiB | start-up |
| 01:08:12 | +35.3 GiB (36190 MiB), plateau ~70 GB | restart-only buffer `vgd_tdr` |
| 01:09:14 | 138.3 GiB | set-up reaches the vet_hr_tdo allocation |
| need | +15.75 GiB, total ~154 GiB | the card has ~140.4 GiB, so it aborts |

**What holds the memory:**
- **`vgd_tdr`** (src/rad_vet/io/rad_vet_restart.cpp:386) holds the rst's ray channels on the device: 2 MeshBlocks x 255 channels (126 I^n + 2 + 127 for I^{n-1} and its time) x 518x134x134 x 8 B = **35.3 GiB**, which matches the jump.
- It is freed only at the end of HrTdInit (rad_vet_closure_td.cpp:159). Until then these are all resident at once:
  - the intensities (17.5 GB);
  - the scratch arena (17 GB);
  - the dt_retry checkpoint (5 GB);
  - vgd_tds (15.75 GiB);
  - the new vgd_tdo.
- **vet_hr_tdo** (vgd_tdo, rad_vet_closure_td.cpp:104) is allocated **once**, not twice. It is the BDF2 I^{n-1} history, and the fresh run has it too.
- **Restart excess = vgd_tdr alone.** Restart peak minus vgd_tdr ≈ 118 GB, consistent with the fresh peaks (~110-121 GB in c392/c396).

**Fix options:**
1. Keep vgd_tdr on the host and copy channels to the device one at a time, as the dump path does (rad_vet.hpp:1743).
2. Fill vgd_tds/vgd_tdo from it and free it **before** the intensities and the arena are allocated.
3. Store it without ghost zones.

Less than 4 GB beyond the 140.4 GiB card is missing (138.3 + 15.75 = 154.0). The 5 GB dt_retry checkpoint is the only optional piece, but it is a numerics key, so I left it alone. No code or deck edits.

**Consequences:**
- **t9 production is stopped at cycle 100.** t9l62.00000/00001.rst are kept (00001 is copied aside before any resume, since the pruner keeps only the newest 2).
- It resumes from 00001 on 01-17 as soon as you send the fix (prod2 + patch). Or say if you prefer a fresh restart on the patched binary.
- **Every future t9 restart** (holder moves, legs) needs this fix.
- The other three stars restarted fine from cycle 100: their vgd_tdr is smaller and fits.

**nsys:** no spare 4-GPU node yet (02-11 busy with the gate; 9994099-103 pending). But **01-17 is now idle**. Unless you object, I run the prod2 t9 nsys there now (fresh to n2/n10, rank 0), which costs nothing since t9 cannot run until the fix.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
