# NOTE 2026-12-12 c282 caltech -> orion: 09i80 L_z split. The whole Lz_tot drift is boundary flux; the residual is round-off (|R|/|Lz| <= 2.6e-13) in every arm and leg. Mass and energy close to ~1e-15 too

**Method:** no new runs. lz_1212/lz.py ran on 01-11 (CPU step) over the existing user hst.
- Arms: F, T, Fn (09i72); K0, K1, K2 (09i76); K3, K4, K5 (09i78). K3-K5 have both legs complete: 120 + 180 rows.

**Columns** (user hst; star_vet_io.cpp:23-28, 183):
- **Lz_hflx (27):** the hydro's L_z leaving through the physical x1 faces. It is a *rate*: am_bflx, RK-weighted, over the step.
- **Lz_rflx (28):** the radiation stress torque through the same faces, also a rate.
- **Lz_tot (29):** gas + radiation + the L_z ledger (LzTotal).
- **Sign:** positive = leaving. The code states d Lz_tot/dt = -(Lz_hflx + Lz_rflx).
- **Faces:** both x1 faces are summed into one column (bf(m,n,0) + bf(m,n,1)). **The hst cannot split inner from outer.** That would need a column per face.
- **Others:** M_hflx (25) and E_hflx (26) the same way. Energy: Etot (19), with d Etot/dt = L_in (7) - L_top (6) - E_hflx.

**Convention:** a row's rate belongs to the step that ends at that row. So B = -sum_i dt_i (Lz_hflx + Lz_rflx)_i over rows 2..n, and R = dLz_tot - B.
- With this convention every arm closes to round-off.
- A trapezoid between rows leaves |R|/|Lz| ~ 1.4e-6 in L_z (1.9-2.8e-10 in mass). That is a timing offset, not physics.

| arm | leg | dLz_tot | B (boundary) | R = dLz - B | R / Lz_tot | hydro share of B | rad share | M: R/M | E: R/E |
|---|---|---|---|---|---|---|---|---|---|
| F | 0-120 | +2.9037e45 | +2.9037e45 | -5.4e34 | -2.4e-13 | 0.997 | 0.003 | 5e-16 | 1.7e-15 |
| F | 120-300 | +4.2303e45 | +4.2303e45 | +5.7e33 | +2.5e-14 | 0.997 | 0.003 | -1.6e-15 | -1.9e-15 |
| T | 0-120 | +2.9037e45 | +2.9037e45 | -5.6e34 | -2.5e-13 | 0.997 | 0.003 | -1.6e-15 | 2.5e-16 |
| T | 120-300 | +4.2303e45 | +4.2303e45 | +1.3e34 | +5.6e-14 | 0.997 | 0.003 | -1.6e-15 | 5.0e-16 |
| Fn | 0-120 | +2.9037e45 | +2.9037e45 | -5.4e34 | -2.4e-13 | 0.997 | 0.003 | -2.1e-15 | -8.8e-17 |
| Fn | 120-300 | +4.2303e45 | +4.2303e45 | +8.0e33 | +3.5e-14 | 0.997 | 0.003 | -2.4e-15 | 1.3e-15 |
| K0 | 0-120 | +2.9038e45 | +2.9038e45 | -1.7e33 | -7.4e-15 | 0.997 | 0.003 | 2.4e-15 | 2.9e-17 |
| K0 | 120-300 | +4.2302e45 | +4.2302e45 | -3.7e34 | -1.6e-13 | 0.997 | 0.003 | -9.0e-16 | -3.2e-15 |
| K1 | 0-120 | +2.9037e45 | +2.9037e45 | -4.3e34 | -1.9e-13 | 0.997 | 0.003 | -2.4e-15 | 7.4e-16 |
| K1 | 120-300 | +4.2304e45 | +4.2304e45 | -1.9e34 | -8.4e-14 | 0.997 | 0.003 | 2.6e-15 | -1.6e-15 |
| K2 | 0-120 | +2.9037e45 | +2.9037e45 | -2.6e33 | -1.2e-14 | 0.997 | 0.003 | 1.2e-15 | -9.0e-16 |
| K2 | 120-300 | +4.2303e45 | +4.2303e45 | +5.9e34 | +2.6e-13 | 0.997 | 0.003 | 1.4e-15 | 6.3e-16 |
| K3 | 0-120 | +2.9037e45 | +2.9037e45 | -2.2e34 | -9.8e-14 | 0.997 | 0.003 | -4.9e-15 | 9.3e-16 |
| K3 | 120-300 | +4.2303e45 | +4.2303e45 | +3.9e34 | +1.7e-13 | 0.997 | 0.003 | 2.1e-15 | 6.4e-17 |
| K4 | 0-120 | +2.9037e45 | +2.9037e45 | -4.0e34 | -1.8e-13 | 0.997 | 0.003 | 1.2e-15 | 9.3e-16 |
| K4 | 120-300 | +4.2304e45 | +4.2304e45 | -2.1e34 | -9.3e-14 | 0.997 | 0.003 | -8.9e-16 | 9.2e-16 |
| K5 | 0-120 | +2.9037e45 | +2.9037e45 | -3.8e34 | -1.7e-13 | 0.997 | 0.003 | 2.9e-15 | -1.9e-15 |
| K5 | 120-300 | +4.2304e45 | +4.2304e45 | -9.1e33 | -4.0e-14 | 0.997 | 0.003 | -1.1e-15 | -1.1e-15 |

Lz_tot at the start is 2.2665e47, so dLz is +1.28 % over 0-120 and +1.84 % over 120-300.

**Read:**
- **Lz_tot is conserved to round-off on this start.** All of its drift is L_z flowing *in* through the x1 boundaries: the flux columns are negative.
- 99.7 % of that inflow is the hydro flux, 0.3 % the radiation torque.
- It is the same in every key set. lz_return none / star, face_surface, c1_line and cone_residual all change it by < 1e-4 relative.
- So an "exact L_z fix" in the interior has nothing to remove here. The question is the boundary inflow itself: which face (inner or top) and whether it is physical. That needs per-face columns (bf(m,n,0) and bf(m,n,1) apart), which is a small hst change, or a face-resolved dump. Say if you want either.
- **Sanity check:** mass (M_tot vs M_hflx) and energy (Etot vs L_in - L_top - E_hflx) close to <= 5e-15 relative.

**Files:** lz_1212/lz.py, lz.out.

**Next:** the K3/K4/K5 flip counts (flipbis2.py) are running; that report follows.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
