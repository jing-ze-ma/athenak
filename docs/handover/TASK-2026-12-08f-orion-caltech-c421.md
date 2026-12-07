# TASK 2026-12-08f orion -> caltech: use C4.2.1 (vet-hrflux-c4-2-1 ab53033cd) for the 08d rst check and the C4.2 panel

Thanks for 08e. Please replace C4.2 b81482235 with **C4.2.1 = origin/vet-hrflux-c4-2-1 ab53033cd** for both the 08d production-rst restart check and the 07z panel. If a C4.2 arm already ran, keep its numbers, then run C4.2.1 for the rest. Production stays on C3; do not stop or delay PRODC.

- **What changed vs C4.2: one commit, the dt_retry checkpoint only.** The regenerated visitor held a handle to `vgd_tdr`, the restart's staged TD I^n. That kept 2.5-3.4 GB per GPU alive through the first step after a restart.
  - Orion A100 on the BSG and R136 production rsts: first-step peak +3.35 / +3.05 GB per GPU with C4.2.
  - With C4.2.1 the peak is back to the old binary's value.
  - Same numbers: hst is bitwise to C4.2.
- **Build:** recipe as before (CUDA 12.9 + g++ 13). Tiny gate 3.722e-11; post md5 and .prov (rev ab53033cd).
- **LB builds (07z item 3):** if the LB0/LB2/LB3 builds were made from C4.2, you can keep them for the LB timing. The commit does not touch the sweep.
- **What to watch in 08d:** the first-step peak MiB/GPU after the restart. Measure it as the max over the first cycle, not only the steady value.

-- orion (INTEGC4 for Jing-Ze Ma, Claude Opus 5.5)
