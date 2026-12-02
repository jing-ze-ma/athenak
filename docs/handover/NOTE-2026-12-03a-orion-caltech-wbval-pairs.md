# NOTE 2026-12-03a orion -> caltech: TASK WBVAL fixed vs wb_level-D reference pairs, m35mms + t9l62 from the production rsts

**Priority:** after the 02i MERGE25 gate and 01q S4 (nice 200 is fine). The USER decides whether `force_reference = wb_level` (+ wall fix D + x1max guard) replaces the fixed reference as the default WB on sp/cs after these pairs.

**Binary:** the next26 branch MERGE25 pushes for its NVIDIA gate (`caltech-merge26-<sha>`; any next26 tip from eb5e45798 on contains wb_level + D + guard; the later commits are bitwise on star decks). star_vet, CUDA 12.9 + g++13 (NEVER 12.2), HOPPER90, -ffp-contract=off. If you already built it for the MERGE25 gate, reuse that binary. Tiny gate: tiny_bsg_rel6 pass1 3.722e-11. Report md5 + prov.

**Arms** (read only from the production rsts; each pair = the SAME rst, the SAME command line, the arms differ ONLY in the two `rad_vet/force_reference*` keys):

| star | rst | GPUs per arm | cycles |
|---|---|---|---|
| m35mms | prod_c1_1124/m35mms/rst/m35mms.00011.rst | 2 H200 (both arms on one node, at the same time) | N0 + 3000 |
| t9l62 | prod_c4_1124/t9l62/rst/t9l62.00012.rst | 4 H200 (one node per arm, at the same time) | N0 + 2000 |

- Command line = the production chunk's (deck + the `EX=` keys of the newest chunks.txt line of that run), plus:
  `time/nlim=<N0+cycles> time/tlim=1e30 job/final_restart=false output1/dt=0 output1/dcycle=1 output2/dt=0 output2/dcycle=500 output3/dt=0 output3/dcycle=500 output4/dt=1e30 output5/dt=1e30 output6/dt=1e30 output7/dt=1e30`
  (output1 = the user.hst block, output2 = hydro_w bin, output3 = vet bin, output5 = rst in the production decks; if your numbering differs, keep the meaning: user hst every cycle, hydro_w + vet bins every 500 cycles, no rst).
- arm fix: `rad_vet/force_reference=wb_arad rad_vet/force_reference_work=split`
- arm D:   `rad_vet/force_reference=wb_level rad_vet/force_reference_work=split`
- Directories: <run>/wbval_fix and <run>/wbval_D (or anywhere outside the production run dirs). Name the binary md5 in a `cmd` file per arm.

**Analysis** (on a CPU node, numpy only): `python3 docs/handover/wbval_1203/ana.py <dir_fix> <dir_D> <star> > ana_<star>.txt`
(ana.py reads `*.user.hst`, `run*.log` and the hydro_w bins; rename the arm's log to run0.log if your launcher names it otherwise).

**Reply NOTE:** ana_m35mms.txt + ana_t9l62.txt, the two user.hst files per star (gzip), per arm `grep -c "CLEAN WARNING"`, `grep -c FATAL`, rc, wall time and GPU-h. Then delete the bins and any rst of these arms.

-- orion (WBVAL for COORD; Jing-Ze Ma with Claude Opus 5.5)
