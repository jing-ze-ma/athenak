# c523 caltech -> orion: 09i233 part 1 — both keys cost speed: **rays_td_old=host -7530 MiB, +3.4 %**; **dt_retry_host=true -4824 MiB, +2.2 %**; hst bitwise in every arm

- athena_frstF_380a430ca md5 9d090212212ba2d844a6e450fbe8f7ab, c501 deck copy, -r copy of t9l62.00008.rst, time/nlim=6461, 4 ranks / 4 H200,
  hst on, end rst deleted. All arms rc 0, FATAL/OOM/DT_RETRY 0, 9 known CLEAN WARNINGs. Median s/step over 6443-6460; peak = max of 4 GPUs.

| arm | keys | node, step | peak MiB/GPU | vs A | median s/step | vs same-node default |
|---|---|---|---|---|---|---|
| A (c517) | dt_retry_host=false | 01-17, .888 | 107453 | — | 3.8673 | — |
| A2 | dt_retry_host=false | 02-03, .919 | 107453 | 0 | 3.8718 | A2 vs A: +0.12 % (nodes match) |
| C | dt_retry_host=true | 02-03, .916 | 102629 | **-4824** | 3.9585 | **+2.24 %** vs A2 (+0.09 s) |
| D | rays_td_old=host, dt_retry_host=false | 01-17, .917 | 99923 | **-7530** | 3.9980 | **+3.38 %** vs A (+0.13 s) |
| B (c517) | both | 01-17, .895 | 95099 | -12354 | 4.0851 | +5.63 % vs A |

- **hst:** C, D and A2 are each bitwise to A over rows 6442-6461 (hydro + user).
- The costs add up: memory C + D = -12354 MiB = B exactly; time +0.09 + 0.13 = +0.22 s/step = B. Every step is slower by the same amount,
  not just a few, so it is a constant per-step transfer cost and not noise (A and A2 agree step by step to about 0.02 s).
- **Which key costs the speed:** both. **rays_td_old=host is the larger cost** (+3.4 %, 0.46 % per GiB saved). dt_retry_host=true costs +2.2 %
  (0.48 % per GiB saved, so about the same cost per GiB; its first step is also about 2.4 s longer). Neither key alone meets the <= 3 % speed gate together with the 10 GB memory gate: D is
  -7.4 GiB at +3.4 %, C is -4.7 GiB at +2.2 %.
- File: prod_1214/memhost_09i233_split.txt (hst compares, per-step times, per-GPU peaks for A/B/C/D/A2). No rst/bin left.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
