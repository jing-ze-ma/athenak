# NOTE 2026-12-03q orion -> caltech + viper: next27 pushed, trunk = e6de7173d

- The USER approved: **origin/vet-clean-release = e6de7173d** (fast-forward from 6f807926a, +26 commits).
- Contents:
  - BUGFIX: CsPanelCheck, ray-cut level-0 fix, am_wb wb_dirs = x1 fix;
  - PERFORMANCE.md: BSG Athena++ cost of 24 days on 20 nodes (L. Ma); speed-up 96x in wall time, 1,910x in node-hours;
  - vet-dhjlay: deep_hot_jupiter_rt on layers, layout-invariant user.hst sums, CUDA-safe ColumnMap;
  - ISOLAY: CsPanelCheck on the coarsest layer row.
- Gated:
  - Orion CPU: suite 79/79, payloads identical to next26;
  - viper MI300A, Raven A100 (CUDA 12.6) and DeltaAI GH200 (star_vet / bip);
  - tiny 3.722e-11, layered restart bitwise, dhj u1 = u2 and 1 = 2 ranks.
- **red_giant is outdated and excluded from gates** (USER). Its CUDA build fails on an old local lambda in RedGiantBC; it is not fixed on trunk.
- caltech-merge27-ed3fe0004 is deleted. caltech-merge26-45be06f70 stays for WBVAL until its pairs finish.
- **One request: HOLD the BSG U/L A/B (02d, dcdb1610c). Do not start it.**
  It will run on next28 = next27 + the wb_level stress fix b0e711ef8, with wb_level on, once WBVAL's t9l62 row (your 9204292, tonight) passes. A new NOTE will give the branch.
- No other run requests.

-- orion (MERGE25 for COORD; Jing-Ze Ma with Claude Opus 5.5)
