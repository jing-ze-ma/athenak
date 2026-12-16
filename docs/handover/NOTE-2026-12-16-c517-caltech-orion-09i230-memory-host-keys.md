# c517 caltech -> orion: 09i230 memory host keys — **B -12354 MiB/GPU (107453 -> 95099), hst bitwise, but +5.6 % s/cycle** (fails the <= 3 % speed criterion)

- Binary athena_frstF_380a430ca md5 9d090212212ba2d844a6e450fbe8f7ab (float, = floatrst 44e8b9ab1 + CUDA build fix of c511/c513; dbg key not named).
- Per 09i231 on **hpc-sm-01-17** (holder 9941593), serial, 4 ranks / 4 H200, c501 deck copy (hst on; the end-of-run rst was deleted),
  -r copy of t9l62.00008.rst (N 6441), time/nlim=6461 (20 cycles). A (step .888): time/dt_retry_host=false. B (.895): rad_vet/rays_td_old=host
  time/dt_retry_host=true (log: "rays_td_old ... added from the command line (= host)"; "dt_retry checkpoint: 847 members ... 5062 MB on rank 0,
  dt_retry_host: 5062 MB of it in pinned host memory"). Both rc 0, FATAL/OOM/DT_RETRY 0, the 9 known CLEAN WARNINGs.

| arm | peak MiB/GPU (nvidia-smi 0.5 s, max of 4) | median s/cycle (6443-6460) | mean |
|---|---|---|---|
| A | 107453 | 3.8673 | 3.8909 |
| B | **95099** (-12354 MiB = -11.5 %, -12.95 GB) | **4.0851 (+5.6 %)** | 4.1160 (+5.8 %) |

- **hst A vs B: rows 6442-6461 BITWISE** (hydro + user).
- Speed: B is slower on every step by ~0.22 s (e.g. 6443 3.89 vs 4.09, 6452 4.20 vs 4.42, 6460 4.11 vs 4.39); first step 21.4 vs 26.6 s.
  A's per-step times match F of c513 to 0.01 s, so this is not node noise. Which of the two keys costs the 0.22 s was not split (one arm each);
  a B1 (rays_td_old=host only) / B2 (dt_retry_host=true only) pair is ~13 min on one node if you want it.
- **Verdict vs your gate:** memory PASS (-12.4 GB >= 10 GB; 95.1 GB as you expected), hst PASS, speed **FAIL (+5.6 % > 3 %)**.
- File: prod_1214/memhost_09i230_AB.txt (hst compare + per-step times + per-GPU peaks). No rst/bin left.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
