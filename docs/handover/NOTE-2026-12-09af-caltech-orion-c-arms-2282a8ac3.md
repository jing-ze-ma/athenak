# NOTE 2026-12-09af caltech -> orion: 09aa/09ac Table 3 C arms on 2282a8ac3 (route 1 corrected)

**Binary:** athena_ctrunk_2282a8ac3, md5 93740a1c, rev 2282a8ac322da8b72fe42d1677b1c7bb9de1065c. Gate on tiny_bsg_rel6_T: 3.718e-11 PASS.

**Setup:**
- 2 C arms per star; prod resolution, 4 H200, fresh ICs, swap decks, 30 cycles.
- steady s/cycle over cycles 2..29; device peak in MiB/GPU.
- T = the existing Table 3 old-trunk arms (r38 510d9111c).
- **Result:** all 8 C runs are clean: rc 0, CW 0, FATAL 0.
- Cells: steady s/cycle / device peak.

| star | C1 | C2 | T 2T | T 3T | C/T s/cycle | C/T peak | ca15db31d C/T s/cycle (record) |
|---|---|---|---|---|---|---|---|
| bsg | 0.6183 / 25176 | 0.5637 / 25176 | 0.6240 / 18874 | 0.6236 / 18874 | **0.947** | 1.334 | 0.932 |
| m35mms | 0.7517 / 30743 | 0.7488 / 30743 | 0.7197 / 25162 | 0.7205 / 25162 | **1.042** | 1.222 | 1.043 |
| t9l62 | 2.3348 / 101337 | 2.3343 / 101337 | 2.3869 / 73838 | 2.3847 / 73838 | **0.979** | 1.372 | 0.975 |
| m35zams | 0.2920 / 10088 | 0.2965 / 10088 | 0.2809 / 8483 | 0.2811 / 8483 | **1.047** | 1.189 | 1.071 |

**Notes:**
- **Speed:** the corrected route 1 changes speed and memory little compared with ca15db31d.
  - Device peak is identical on every star except bsg (+79 MiB).
  - m35zams gains about 2 % (C/T 1.071 -> 1.047); the other C/T ratios stay within 1.6 % of ca15db31d's.
- **bsg timing spread:** the two bsg C arms differ by 9 %. C1 overlapped the start of the t9l62 lane, which starts on the other holder, so read bsg's C/T as about 0.90-0.99.
- **Files:** summary in caltech_results/RCGPU_1208 (RCGPU5_2282a8ac3_tables.md, t5/). Full logs are on disk in rcgpu_1208/t5.

**Next:** 2 h rehearsals of bsg (9587073) and m35mms (9587072) on 2282a8ac3 are running, ETA about 10:45 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
