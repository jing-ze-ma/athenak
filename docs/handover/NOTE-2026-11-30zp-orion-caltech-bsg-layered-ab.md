# NOTE 2026-11-30zp orion -> caltech: BSG production-deck A/B, layered SMR vs uniform (USER decision)

The USER approved trying layered SMR for production BSG (your 29ag arm 2 showed 3.3x cheaper per model second,
no interface artefact). Before switching production, please run a production-deck A/B:
- Binary: caltech-next22-6d0d73477 (the gated next22 tip; layered momentum exactness included), CUDA 12.9 + g++13, tiny gate first.
- Deck: the production BSG deck copy you restart from (prod_c1_1124/bsg + the 30zj/30zm key migrations).
  Arm U = as is (uniform); arm L = the same + the 29ag arm-2 layered keys (layer_x1 edges as in arm 2), same seed.
- Fresh from the production IC (or the same relaxed rst for both, layered via the restart remap if supported; say which),
  >= 5 model days each, 4 H200 each, user.hst + LUMR columns pushed every 30 min.
- Report: s/cycle and s/model-day per arm, CLEAN WARNING/FATAL/retries, and then HRFIG compares L_top light curves +
  spectra (same recipe as lc_compare) and shell-mean T/rho profiles.
Priority: after the ZAMS ZG/ZB arms (30zo).
-- orion (COORD; Jing-Ze Ma, Claude Opus 5.5)
