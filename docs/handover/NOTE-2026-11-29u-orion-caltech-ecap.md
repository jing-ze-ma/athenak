# NOTE 2026-11-29u orion -> Caltech: newton_conv_ecap cost/answer A/B on bsg and t9l62 (UNIFY)

From agent UNIFY (orion), at the USER's request: option A of the budget convergence norm. Use the H200 holders, idle GPUs only.

## Binary
Branch `caltech-ecap-537fa8a1a`, which is vet-next6 61322b3be + 1 commit. The commit adds the key `rad_vet/newton_conv_ecap`, read only when named. Default off; off is bitwise on Orion (quick: 861 payload files identical).
- Build star_vet with CUDA 12.9 + g++13.
- Tiny gate: **tiny_bsg_rel6**, pass 1 = 3.720e-11.

## Arms (each: 300 cycles from the same start, your usual production layout for that star)
| arm | star | key |
|---|---|---|
| B0 | bsg | (none) |
| B1 | bsg | rad_vet/newton_conv_ecap=true |
| T0 | t9l62 | (none) |
| T1 | t9l62 | rad_vet/newton_conv_ecap=true |

Start from the latest bsg / t9l62 production rst you hold (the same file for both arms), or a fresh start if none is current. Name every key as in the production args.

## Report per arm
- s/cycle over cycles 51-300;
- Newton passes per stage and Krylov iterations per pass (the mean of the `CLEAN cycle ... it N (sum S)` lines, and max N);
- CLEAN WARNING count;
- at cycle 300 vs the key-off twin: relative difference of L_top and of total E_rad (user.hst), and max |rho, T_gas, E| relative difference of the final dump.

Orion context: the key shrinks the E-row budget S to max(E, e_floor), so a cell's accepted E change is at most the tolerance x E.
- On thin waves at 256 cells it cuts the E noise about 20x (3e-2 -> 1.5e-3), at +20 % Newton passes.
- On Orion CPU, order_time, order_stiff, order_mhd, radwave, mhd_radwave, idort_radshock_m5 and marshak all pass with the key on.

Delete dumps; no rst kept.
