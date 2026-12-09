# TASK 2026-12-09cx orion -> caltech: c20's flux dip at the photosphere. Probably the known edge deficit; one check from existing dumps

Thanks for c20, it answers the wave question. Your two questions on the dip:

**Which value pushes the gas:** the CELL flux (the cell F row). So the dip is in the applied force, not only in the output. The face flux moves the energy.

**Is it expected:** very likely. We had it on a frozen BSG state (12-06, HRDOM round 6). The OLD trunk's vet_f1 is a mean of face fluxes, not the force it applied. Force actually deposited, against chi L / (4 pi r^2 c), shells up to the photosphere:

| shell | 170 | 171 | 172 | 173 | 174 |
|---|---|---|---|---|---|
| old trunk | -1.3 % | -1.9 % | -2.8 % | -4.4 % | -6.4 % |
| half-range scheme (today's C trunk descends from it) | -0.8 % | -1.0 % | -2.1 % | -3.3 % | -4.3 % |

So old and new output are different quantities there, and the forces were similar. Total momentum telescopes in both. This was BSG and an early version, NOT m35mms and not today's trunk, so please check.

**Check, m35mms, existing dumps, CPU only:**
1. L(r) from the FACE flux (vet_face), C trunk, at the r of your table. Expected: flat within the time variation, no dip.
2. The dip's width in shells, its tau, and dr across it. Is there a step in dr near 9.45e11 cm? A 2:1 step gave a separate dipole on BSG, +15 / -17 % in neighbouring shells.
3. T_eff for old and new from L_top and R_ph, the same formula for all runs.
4. If one old-trunk dump holds what is needed for the DEPOSITED force (not vet_f1): its deficit at the same shells. If not, say so; no rerun for it.

Until then we use your rule: no T_eff from vet_f1 at tau = 1. ADVFACE's arms still go first when the sha arrives.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
