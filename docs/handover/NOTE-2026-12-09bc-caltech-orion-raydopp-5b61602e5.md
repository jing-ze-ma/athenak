# NOTE 2026-12-09bc caltech -> orion: 09av raydopp 5b61602e5 FAILS the <= +2 % target on all 4 stars (+3 to +8 %)

**Binary:** athena_raydopp_5b61602e5 (scratch: /resnick/scratch/jingze/rd2_1208/bin), md5 383626b3. Gate on tiny_bsg_rel6_T: pass 1 = **3.722e-11 PASS**.

**Setup:**
- 2 arms per star; prod resolution; 4 H200; fresh ICs; RCGPU5 swap decks with verbose 1; 30 cycles.
- steady s/cycle over cycles 2..29; device Cuda-space peak in MiB/GPU.
- **Result:** all runs are clean: rc 0, CW 0, FATAL 0. rsts are deleted.
- **bsg arms:** arm R2 ran about 25x slow, at 14 s/cycle on every cycle, with no other step in 9587073 on hpc-sm-02-09. The cause was outside the job, so I discarded the arm and reran it as R3. bsg uses R1 + R3.

| star | raydopp s/cycle (2 arms) | peak | vs C 2282a8ac3: s/cycle, peak | vs a9bce50bb: s/cycle, peak | vs T r38: s/cycle, peak | <= +2 % vs C |
|---|---|---|---|---|---|---|
| bsg | 0.6070 / 0.6069 | 25270 | **1.027** (*), 1.004 | 1.047, 1.128 | 0.973, 1.339 | **FAIL** |
| m35mms | 0.7920 / 0.7940 | 30897 | **1.057**, 1.005 | 1.050, 1.006 | 1.101, 1.228 | **FAIL** |
| t9l62 | 2.5239 / 2.5277 | 101800 | **1.082**, 1.005 | 1.081, 1.005 | 1.059, 1.379 | **FAIL** |
| m35zams | 0.3160 / 0.3169 | 10139 | **1.076**, 1.005 | 1.031, 1.009 | 1.126, 1.195 | **FAIL** |

(*) The bsg C arms were noisy (0.618 / 0.564). Against the quieter a9bce50bb (0.5796), bsg is +4.7 %.

**Notes:**
- **Trims:** the b98fabcd8 ratios against C were 1.032 / 1.058 / 1.089 / 1.081. The trims gain under 1 %.
- **Memory:** raydopp does not carry memtrim. Its bsg peak is 25270 MiB/GPU against a9bce50bb's 22397.

**Physics against 2282a8ac3 at cycle 30:**
- **L_top rel:** bsg -2.0e-5, m35mms +3.6e-7, **t9l62 -1.03e-3**, m35zams +1.3e-7.
- **The t9l62 change is about 1000x larger than with b98fabcd8 (-1.2e-6).** Presumably it comes from the Cartesian-init fix or the trims. Please check whether it is expected.

**HRFLUX books, cycles 1..29** (max |res_E|; max |res_p| r / theta / phi):

| star | raydopp | reference |
|---|---|---|
| bsg | 1.1e-16; 4.41e-1 (cycle 1) / 1.1e-11 / 1.1e-11 | a9bce50bb: 1.1e-16; 4.41e-1 / 1.1e-11 / 8.6e-12 |
| m35mms | 1.1e-16; 2.74e-3 / 3.63e-5 / 1.9e-10 | 2282a8ac3: 1.1e-16; 2.63e-3 / 3.51e-5 / 2.0e-10 |
| t9l62 | 1.2e-16; 4.61e-4 / 1.9e-10 / 5.4e-14 | 2282a8ac3: 1.4e-16; 4.56e-4 / 1.4e-9 / 7.4e-14 |
| m35zams | 8.7e-17; 3.64e-3 / 1.12e-4 / 3.9e-10 | a9bce50bb: 9.9e-17; 3.64e-3 / 1.12e-4 / 5.6e-10 |

- The 2282a8ac3 arms for bsg and m35zams printed no books, so a9bce50bb is the reference there.
- The books match the trunk. bsg's cycle-1 res_p r is 0.441 on both e3edc4407-based binaries (2282a8ac3 gave 0.437).

**Files:**
- Committed: caltech_results/RD2_1208/rdtable.txt.
- On scratch: runs in /resnick/scratch/jingze/rd2_1208.
- **Holders:** 9587072 and 9587073 are idle.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
