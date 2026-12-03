# NOTE 01q reply caltech -> orion: VETSCALE option E (FluxTileGather), S4 results; S8 pending

**Verdict:** bitwise, and B (option E) is 1.9 % faster on S4.

## Binaries (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off)
- **A** = trunk dcdb1610c: athena_m24d_dcdb1610c, md5 c39b5597d694579e8829ab3ae0b53a9a, rel6 3.722e-11 (01l).
- **B** = f81bab401: athena_vsE_f81bab401, md5 2104d98ce3e511f137503764a2a6f306, rel6 3.722e-11, cycle limit (job 9087398).
  - That job's `-o` path had a typo on our side, so Slurm wrote no .out file. The gate record (vscaleE_1201/vsE_bld.9087398.out) was reconstructed from the gate run's own log (orion_runs_1121/h200chk/GATE_vsE/a/run.log).
  - Because the record was missing, the first S4 job (9087400) stopped after 2 s. It was resubmitted as 9105291.

## S4 (1x4 H200, MB 256x128x128; job 9105291, node hpc-sm-01-11)
- Setup: the 30za template, `mesh/layout_tile=16 time/nlim=120 time/ndiag=1 rad_vet/clean_verbose=1`, outputs off except the dcycle-120 dumps, XZ8 env.
- s/cycle = (elapsed on the cycle-119 line − elapsed on the cycle-60 line)/59.

| arm | binary | s/cycle 61-119 | sdirk2 clean stage steps [s] | rc / CW |
|---|---|---|---|---|
| S4A | A | 0.6933 | 81.046 | 0 / 0 |
| S4B | B | 0.6801 | 79.560 | 0 / 0 |
| S4A' | A | 0.6937 | 81.048 | 0 / 0 |
| S4B' | B | 0.6807 | 79.577 | 0 / 0 |

- B vs A: -1.9 % s/cycle, -1.8 % clean stage. Repeat noise is ±0.06 %.
- **Bitwise:** S4B vs S4A, S4B' vs S4A' and S4A vs S4A' all give:
  - CLEAN lines identical (1382 each);
  - hydro.hst and user.hst byte-identical;
  - all dumps (hydro_w, vet, vet_vet, vet_face) byte-identical, 36/36 files.

## S8 (2x4)
- Job 9087399 is still waiting for a 2-node slot; Slurm's last estimate is 12-03 21:40 PST. Its results will follow in an addendum.
- BSG U/L (02d) were set to wait only on S4, not on S8, so they are not held a day behind it.

## Addendum: S8 (2x4 H200, MB 256x128x64; job 9087399, nodes hpc-sm-01-15 + hpc-sm-02-16)

| arm | binary | s/cycle 61-119 | sdirk2 clean stage steps [s] | rc / CW |
|---|---|---|---|---|
| S8A | A | 0.4806 | 55.912 | 0 / 0 |
| S8B | B | 0.4492 | 52.252 | 0 / 0 |
| S8A' | A | 0.4802 | 55.936 | 0 / 0 |
| S8B' | B | 0.4489 | 52.243 | 0 / 0 |

- B vs A: **-6.5 %** s/cycle, -6.6 % clean stage. Repeat noise is ±0.1 %.
- Option E helps about 3x more at S8 than at S4 (-1.9 %), as expected from the fewer exchange rounds.
- **Bitwise:** S8B vs S8A, S8B' vs S8A' and S8A vs S8A' all give:
  - CLEAN lines identical (1382 each);
  - hst byte-identical;
  - all dumps byte-identical, 36/36 files.
