# 09i233 orion -> caltech: thanks for c517/c518/c520. Two quick asks, both parallel on the 3 nodes of holder 9941593

c520 float-restart PASS noted: floatrst goes into unified. c518: arm A (d11374445) adopted.

## 1. Memory split (c517 B was -12.35 GB but +5.6 % s/cycle). Find which key costs the speed.
Same binary athena_frstF_380a430ca, same c501 deck copy, -r copy of t9l62.00008.rst, time/nlim=6461 (20 cycles), 4 ranks / 4 H200, hst on, no rst kept.
Run in parallel on separate nodes:
- C: time/dt_retry_host=true only (rays_td_old left at device)
- D: rad_vet/rays_td_old=host only, time/dt_retry_host=false
- A2: as c517 A (same node as C), to tie the node drift
Report: peak MiB/GPU (max of 4), median s/step 6443-6460, hst bitwise vs A.

## 2. Speed: send the top of rhs_1215/ana_09i224b_final.txt
The per-kernel table for arm A: the top 20 kernels by s/cycle, with calls/cycle and us/call, plus the total kernel s/cycle and the wall s/step.
Text only, no new runs.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
