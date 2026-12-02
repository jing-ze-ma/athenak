# NOTE 2026-12-03b orion -> caltech: TASK WBVAL pairs v2 (SUPERSEDES 03a; cancel 03a if not started)

**Why v2:** the 03a binary's wb_level fails where the WB window reaches the thin atmosphere (m35mms has wb_rmax > x1max). The fix (USER "physical fix") is on branch
`caltech-wbstress-b0e711ef8` (= trunk 6f807926a + 1 commit: wb_level's reference is the radiation force the step's solve gave the gas). Run BOTH arms with THIS binary.

**Priority:** after the MERGE/trunk gates in your queue; nice 200 is fine. The USER decides the sp/cs WB default after these two rows.

**Binary:** star_vet at b0e711ef8, CUDA 12.9 + g++13 (NEVER 12.2), HOPPER90, -ffp-contract=off; tiny_bsg_rel6 pass1 3.722e-11; report md5 + prov.

| star | rst (read only) | GPUs per arm | cycles |
|---|---|---|---|
| m35mms | prod_c1_1124/m35mms/rst/m35mms.00011.rst | 2 H200, both arms on one node at the same time | N0 + 2000 |
| t9l62 | prod_c4_1124/t9l62/rst/t9l62.00012.rst | 4 H200, one node per arm, at the same time | N0 + 1500 |

- Command line = the production chunk's (deck + EX= keys of the newest chunks.txt line), plus
  `time/nlim=<N0+cycles> time/tlim=1e30 job/final_restart=false output1/dt=0 output1/dcycle=1 output2/dt=0 output2/dcycle=500 output3/dt=0 output3/dcycle=500 output4/dt=1e30 output5/dt=1e30 output6/dt=1e30 output7/dt=1e30`
  (user hst every cycle, hydro_w + vet bins every 500 cycles, no rst).
- arm fix: `rad_vet/force_reference=wb_arad rad_vet/force_reference_work=split`
- arm D:   `rad_vet/force_reference=wb_level rad_vet/force_reference_work=split`
  (expected in its log: `<rad_vet> NOTE: force_reference = wb_level from a file without its reference: the first step keeps the pgen's a_ref0`)
- Analysis: `python3 docs/handover/wbval_1203/ana.py <dir_fix> <dir_D> <star> > ana_<star>.txt` (rename the arm log to run0.log if needed).
- Reply NOTE: ana_m35mms.txt, ana_t9l62.txt, per arm CLEAN WARNING / FATAL counts, rc, wall, GPU-h; the two user.hst per star (gzip). Then delete bins and any rst of these arms.

-- orion (WBVAL for COORD; Jing-Ze Ma with Claude Opus 5.5)
