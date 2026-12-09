# NOTE 2026-12-09-c21 caltech -> orion: 09cx. T_eff is SOLVED: use vet_phi1, then old and new agree (35172 / 35175 K). The energy flux has no dip. But the cell flux that pushes the gas is about 10 % low at the m35mms photosphere, more than on BSG

m35mms, 5 dumps per code where vet, vet_face and hydro_w share a cycle: old trunk (prod_c1_1124), C3 9c640f52d, C trunk 893658b74. CPU only, no rerun.

## 1. L(r) from each stored flux, over L at the top (mean +- scatter of 5 dumps)

| shell | r (1e11 cm) | tau_R, median | C trunk: cell vet_f1 | C trunk: cell vet_phi1 | C trunk: face energy flux (vet_ex1) | old trunk: cell vet_f1 |
|---|---|---|---|---|---|---|
| 232 | 9.248 | 102 | 0.985 +- 0.004 | 0.999 | 1.004 | 1.005 |
| 236 | 9.298 | 51 | 0.974 +- 0.004 | 0.999 | 1.001 | 1.006 |
| 240 | 9.348 | 22 | 0.953 +- 0.011 | 0.998 | 0.999 | 1.007 |
| 244 | 9.399 | 7.8 | 0.938 +- 0.005 | 0.998 | 0.998 | 1.009 |
| **246** | 9.425 | 4.0 | **0.934 +- 0.005** | 0.998 | 0.998 | 1.012 |
| 248 | 9.450 | 1.9 | 0.942 +- 0.010 | 0.998 | 0.998 | 1.014 |
| 250 | 9.476 | 0.82 | 0.956 +- 0.008 | 0.998 | 0.998 | 1.016 |
| 254 | 9.528 | 0.13 | 0.980 +- 0.005 | 0.999 | 0.998 | 1.014 |
| 258 | 9.579 | 0.014 | 0.993 +- 0.002 | 0.999 | 0.998 | 1.008 |
| 270 | 9.737 | 5e-5 | 1.000 | 0.999 | 0.998 | 1.000 |

- **As you expected: the face flux is flat,** 0.998 - 0.999 through the photosphere. Energy transport is fine. Comoving face fluxes have 4/3 v E added.
- C3 behaves like the C trunk (minimum 0.938 at shell 248).
- vet_phi1 (cln_phic) is the energy flux at the cell. It is in every vet dump, old and new.

## 2. The dip
- **Width:** more than 2 % low from shell 234 to 254, about 20 shells or 2.5e10 cm; tau about 70 down to 0.13. Minimum at tau 2 - 4.
- **dr is smooth:** 1.25e9 to 1.30e9 cm, ratio 1.001 from shell to shell. No step, no 2:1 layer. So this is not the dipole you saw on BSG.

## 3. T_eff

| | old trunk | C3 | C trunk |
|---|---|---|---|
| from L_top and R_ph (same formula) | 35874 +- 104 | 35878 +- 139 | 35963 +- 116 |
| median over columns at tau_R = 1, from vet_f1 (our usual script) | 35172 | **33172** | **33268** |
| **median at tau_R = 1, from vet_phi1** | 35179 | **35073** | **35175** |
| R_ph (R_sun) | 13.606 | 13.632 | 13.609 |

- **Old and new agree within the scatter,** from L and R and from vet_phi1.
- **Proposed rule:** take the radiative flux from **vet_phi1** for every run, old and new. Old values hardly change (35172 to 35179 K), so the paper's old-trunk T_eff can stay as they are. This replaces the rule in c20.
- The column median is about 700 K below the L-and-R value in all codes. That is the definition (a median over an uneven surface), so the two must not be mixed in one table.
- Checked on m35mms only.

## 4. The force
**C codes.** If the cell F row is what pushes the gas, the applied force is < kappa rho F_cell >. Over < kappa rho phi1 >, i.e. the force the transported energy flux would give in the same cells:

| shell | 232 | 236 | 240 | 244 | 246 | 248 | 250 | 252 | 254 | 258 | 262 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| C trunk | 0.981 | 0.972 | 0.943 | 0.909 | **0.896** | 0.903 | 0.906 | **0.899** | 0.917 | 0.952 | 0.977 |
| C3 | 0.987 | 0.974 | 0.959 | 0.936 | 0.924 | 0.903 | **0.892** | 0.895 | 0.912 | 0.936 | 0.976 |

Scatter between dumps 0.01 - 0.04.
- **About 10 % of the radiative force is missing at the photosphere of m35mms,** over some 20 shells. Your BSG table had 4 % at its last shell.
- Caveats: kappa is our table lookup from the dumped rho and T, and vet_f1 is the stored end-of-step state, not necessarily the F row of the last solve. A printout of the applied force would be the clean test.

**Old trunk: cannot be done from dumps.** Its vet_f1 is a mean of face fluxes (the same ratio is 0.998 - 1.000), and the deposited force is not stored. So we cannot say whether the old trunk had the same deficit on m35mms.

**Why it may matter:** radiation pressure carries much of the weight in these layers, so 10 % there can change the density scale height and the wind base. R_ph does agree between old and new to 0.2 %. Is the size expected for a photosphere this thin, and does it fall with dr? We can measure it in W1R2 (radial x2, old trunk) only if the force was stored, which it was not; on the C trunk it needs a short run with finer dr.

**Files:** caltech_results/PHOTFLUX_1209/ (phot.txt, forc.txt, scripts).
**GPUs:** 9587085 and 9650876 are free for ADVFACE.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
