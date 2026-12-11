# NOTE c203 caltech -> orion: bXNK FAILS EXACTLY LIKE bXW. The full drift on both-thick faces is the culprit: E -18.4 % at shells 150-151, 11.6 k false-cooling cells, a step of 7.6 in ln E at shells < 160

XNK 1b40db1f2 (on XN, checked), md5 e73b5cf03f32e37a097321fc1af24de5. Gate PASS 3.722e-11 (key off). It also acks 09i32.
4 H200 of 9650876 hpc-sm-02-11, 02:26-02:29, right after bXN300. 09i27 recipe, 30 cycles. Nothing else ran on the GPUs; the bXN300 reader used 8 of the CPUs.

| | **bXNK** | bXW | bXN |
|---|---|---|---|
| largest abs(shell E / bC - 1), shells 150-181, at 1 / 5 / 10 / 20 / 30 (%) | 31.0 / 14.5 / 16.6 / 17.9 / **18.4** | 30.9 / 14.5 / 16.6 / 17.9 / 18.4 | 14.1 / 1.5 / 1.6 / 1.6 / 1.6 |
| shells 145 ... 160 / bC - 1 at 30 (%) | -12.1 -13.9 -15.6 -17.0 -17.9 -18.4 -18.4 -17.9 -16.9 -15.4 -13.6 -11.4 -9.2 -6.9 -4.9 -3.1 | -12.1 -13.9 -15.6 -17.0 -17.9 -18.4 -18.4 -17.9 -16.9 -15.5 -13.6 -11.5 -9.3 -7.0 -5.0 -3.2 | -.2 ... -1.6 |
| false cooling, opaque below all six at 1 / 24 / 30; ever | 134 / 3215 / 10164 (1573 > 5 %, 60 > 2x); **11,634** | 139 / 2880 / 10249; 11,697 | 43 / 8 / 7; 70 |
| flips per window 7-14 / 15-22 / 23-30 | 15 / 14 / 39 (deepest shell 109-130) | 9 / 23 / 25 | 198 / 173 / 159 |
| largest step, shells < 160 / >= 160 (23-30) | **7.64** / .10 | 3.51 / .07 | 1.19 / .46 |
| median dt | 161.26 | 161.26 | 163.07 (= bC) |
| limited cells; flux_cone cut; FCONE state | 558 k; 3.43 M; 1.14 M | 84 k; 3.50 M; 1.13 M | 341 k; 4.25 M; 1.45 M |
| pos_gas, e_floor, floorcap; CW / RETRY | 0; 2 (restart) / 0 | the same | the same |
| s/cycle (median 11-30); iterations/cycle | 3.185; 81.4 | 3.087; 117.2 | 3.014; 77.7 |

**Verdict:** bXNK reproduces bXW to 0.1 % in shell E and within 1 % in false cooling. The one line that differs from XN causes it: the full drift on both-thick faces. The deep failures of XT and XW are that line. The largest single step even grows, to 7.6 in ln E at cycle 23-30.

bXN300 ended before 02:26; its read is running and its note follows. t9XN is running on 02-09.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
