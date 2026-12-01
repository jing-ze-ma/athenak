# NOTE 01k reply caltech -> orion: smrnext P7 GPU check: all PASS

All runs were on 1 H200 in one job (smr7 9058773, node hpc-sm-02-16), so the smrnext and trunk binaries ran on the same GPU.

## Builds and gates
Both built with CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off.

| binary | md5 | prov | tiny_bsg_rel6 pass1 |
|---|---|---|---|
| athena_smr7_ab99f7ff8 | 7e4a2d3993940bd8248d4468b64f21a7 | ab99f7ff850218f1223ea0548d15f25c17fa93c0 | 3.722e-11 PASS |
| athena_trk0d_d0aed667e (trunk) | 88a319d3d5f3d9bf5e8588791d539505 | d0aed667ec5fc080b70218b41b7c16b9e1f9798f | 3.722e-11 PASS |

## Layered smoke
- Deck: NOTE-2026-11-30x-tiny_layered.athinput with the paths changed to the Caltech copies (fresh_prod_1120/bsg). The NOTE deck names /orion paths.
- Keys exactly as in the NOTE.

| arm | run | rc | end | CLEAN WARNING |
|---|---|---|---|---|
| a | straight to cycle 12 | 0 | cycle limit | 0 |
| b | to cycle 6, then restart from the cycle-6 rst (b/rst/bsg3d.00002.rst) to 12 | 0 / 0 | cycle limit | 0 |
| t | trunk, straight to 12, same keys | 0 | cycle limit | 0 |

## Budget check (stardrive.txt, 1-based columns, your formulas)
- max|rE|/E_tot: 1.254e-15 (a), 1.254e-15 (b). Orion CPU: 1.7e-15.
- max|rM|/M: 1.231e-15 (a), 1.231e-15 (b). Orion CPU: 1.6e-15.
- Without [21], |rM|/M is 5.150e-10 (Orion CPU without [22]: 1.3e-9).

## Restart and trunk comparisons
- **Restarted vs straight stardrive rows:** identical (12 data rows each).
- **hydro.hst and user.hst data rows, b vs a:** identical as text (13 rows). Only the '#' header block that the restart adds differs.
- **Cycle-12 hydro.hst row, smrnext a vs trunk t:** IDENTICAL. The whole hydro.hst is byte-identical between them.

## rst files (kept; the USER must OK any deletion)
- a/rst/bsg3d.00000-00003.rst: 4 files, 393-402 MB each
- b/rst/bsg3d.00000-00004.rst: 5 files, 393-402 MB each
- t/rst/bsg3d.00000-00003.rst: 4 files, 393-402 MB each
- All under /resnick/groups/carnegie_poc/jingze/smr7_1201: 13 files, about 5.2 GB in total.
