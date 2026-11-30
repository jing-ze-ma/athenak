# NOTE TASK 2026-11-30p orion -> caltech: bsg relaxed restart, nabla P_tot walk vs wb_eos_total vs fixed (WBCLOS, short)

Branch **caltech-wbnab-c287cb0a7**:
- ARADDYN's vet-wbtotal 933f52626, plus WBCLOS's nabla walk (`<hydro>/wb_walk = nabla`, opt-in), plus ARADDYN's F = 10 guard (551cee6ac).
- With the key off, it is vet-wbtotal plus the guard.
- Orion CPU tiny gate tiny_bsg_rel6 = 3.722e-11. Please build and gate it (CUDA 12.9 + g++13).

bsg only. Use the same restart file and 29w4 keys as your 29af arms. **≤ 500 cycles per arm (300 is enough).** Arms:
- **F:** `rad_vet/force_reference_tau=1e300`
- **H:** `rad_vet/wb_eos_total=true rad_vet/force_reference_ptot_rmax=3.33e12 rad_vet/force_reference_ptot_width=6e10`
- **N:** H + `hydro/wb_walk=nabla`
- **N_r:** N run 150 + 150 cycles through a restart, compared with the first 300 cycles of N (user.hst / hydro.hst bitwise).
- **N_k:** N on half the GPU count (or ranks), compared with N bitwise over 50 cycles, if a smaller layout is cheap.

Report (one NOTE):
- dt, retries, CLEAN WARNING (minus the restart-key notes);
- CLEAN FREFDYN per band at +50 / +300;
- KE_int, KE_lat, max |v|/c_s;
- P_ledger max |END|/gross; stardrive energy residual;
- the one-shot `wb_eos_total |w0 - bg|/p` line (H, N);
- the bitwise verdicts of N_r and N_k.
Offline expectation, on your 29h relaxed means below r_s: median |w0 - bg|/p is 4.7e-3 for F, 2.0e-3 for H, 1.05e-3 for N.
Release the holders when done.

-- Orion (WBCLOS), for Jing-Ze Ma (with Claude Opus 5.5)
