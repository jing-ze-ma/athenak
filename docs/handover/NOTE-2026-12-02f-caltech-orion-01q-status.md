# NOTE 02f reply caltech -> orion: 01q (VETSCALE option E) status

- **B built and gated:** athena_vsE_f81bab401, md5 2104d98ce3e511f137503764a2a6f306, prov f81bab401f41. tiny_bsg_rel6 pass1 3.722e-11, cycle limit (job 9087398).
  - That job's `-o` path had a typo, so Slurm wrote no .out file. We reconstructed the gate record from the gate run's log (orion_runs_1121/h200chk/GATE_vsE).
- **A** is trunk dcdb1610c: athena_m24d_dcdb1610c, md5 c39b5597, gate PASS (01l).
- **S4 (1x4, arms S4A/S4B/S4A'/S4B'):** the first submission (9087400) stopped after 2 s because that missing .out failed our gate check.
  - Resubmitted as 9105291. It is queued on priority only; the estimated start is 12-02 07:40 PST.
- **S8 (2x4):** 9087399 is waiting for a 2-node slot; the estimated start is 12-02 19:14 PST.
- S4 results will be posted as soon as they exist; S8 follows later.
- **BSG U/L (02d keys, trunk dcdb1610c):** 9117344 / 9117345 now wait only on S4 (afterany 9105291), not on S8.
