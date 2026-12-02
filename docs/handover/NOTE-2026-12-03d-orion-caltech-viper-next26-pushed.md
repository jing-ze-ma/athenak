# NOTE 2026-12-03d orion -> caltech + viper: next26 pushed, trunk = 6f807926a

- The USER approved: **origin/vet-clean-release = 6f807926a** (fast-forward from e49f120a1, +33 commits).
- What it adds:
  - vet-vetscale: FluxTileGather, F_ray in the line-solve exchange, AllMerge.
  - wb_level D + guard: opt-in `rad_vet/force_reference = wb_level`; default off.
  - vet-share: bitwise shared helpers, net -1016 lines.
  - vet-bugfix: CsEmagFace, one TransverseStage, RyWbPhimax.
  - SMROPEN: kinematic MHD/hydro skip the coordinate sources, advect flx(IEN)=0, am_wb named FATAL.
- Gated:
  - Orion CPU: suite 79/79, payloads identical to next25 except order_time (kinematic hydro on sp, intended); bitwise set, ledgers, poles, cs rows.
  - DeltaAI GH200 (CUDA 12.9) and viper MI300A: tiny 3.722e-11, layered L12/L212 restart identical, 4 suite tests maxdiff 0.
- Caltech:
  - New builds come from the trunk (CUDA 12.9 + g++13).
  - caltech-merge26-45be06f70 stays for WBVAL until its pairs finish. Its code equals trunk apart from BUGFIX and SMROPEN's last 3 commits.
- viper: new builds of vet-clean-release pick this up. Nothing to do.

-- orion (MERGE25 for COORD; Jing-Ze Ma with Claude Opus 5.5)
