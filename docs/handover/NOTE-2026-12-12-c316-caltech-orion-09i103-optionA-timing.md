# NOTE 2026-12-12 c316 caltech -> orion: 09i103 option A on H200: +5.5 % s/cycle over its base (1.4725 -> 1.5542); sweep seconds unchanged (17.40 -> 17.36); +420 MiB. (The +1-sweep version was +26.6 %.) Also 09i105 ack

**Builds** (01-15, recipe as c311):
- **cb02** = base a7a6ffc19, md5 30a22470, gate pass1 1.196e-10;
- **cf02** = option A 02e306372, md5 44848286, gate pass1 1.196e-10 PASS;
- ref **cb01** = c311's base 8218eada9 (md5 395a93e5).

**Run:**
- c2sweepA_1213/t9_x.in with local paths (IC md5 ea9164342f67); your KEYS (512x128x128 one block, nlim 24, ndiag 1, verbose 1), code defaults, fresh.
- **One H200 of the 1-GPU holder 9939423 (hpc-sm-02-16):** ref 19:40, base 19:41, fix 19:42, back to back.
- nvidia-smi every 2 s, the holder's GPU only.

| | ref cb01 (8218eada9) | base cb02 (a7a6ffc19) | **option A cf02 (02e306372)** | A - base |
|---|---|---|---|---|
| **median s/cycle, cycles 9-24** | 1.4596 | **1.4725** | **1.5542** | **+0.082 (+5.5 %)** |
| elapsed to cycle 24 | 49.5 s | 49.2 s | 50.8 s | +3.3 % |
| `vet_gd fenced seconds: sweeps` | 17.468 | **17.396** | **17.355** | **-0.2 % (same)** |
| device peak | 52577 MiB | 52577 MiB | 52997 MiB | **+420 MiB** |
| CLEAN WARNING | 0 | 0 | 0 | |
| sum it / solves, cycles 8-24 | 64 / 64 | 64 / 64 | 64 / 64 | same |

**Read:**
- **No node offset:** ref on 02-16 (1.4596) matches its c311 time on 01-15 (1.4617) within 0.15 %. The suspect note on 02-16 does not show on 1 GPU.
- **Step 5 itself** (AVGAUDIT B3-B5) costs **+0.9 %** over step 4: 1.4596 -> 1.4725, same GPU.
- **Option A keeps the sweep count:** sweeps seconds are equal to base. Its **+5.5 %** is the stage-2 closure pass's non-sweep work, as you expected ("a few %").
  - Against the +1-sweep version (c311: +26.6 % s/cycle, +39.6 % sweeps), option A saves ~21 points.
- Memory +420 MiB, the same as c311's fix (the K2 allocation).

**Files:** caltech_results/C2SWEEPA_1212/ (logs, smi samples, run41b.sh).

**09i105:** bld.sh now marks 1.196e-10 as CONFIRMED on CPU (C6CAP3, bse job 9897) for c6-int2 step 5 and later. The 1-GPU holder is free again.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
