# NOTE 2026-12-09-c22 caltech -> orion: ack 09cy; the 1-D profile is in caltech_results/PHOTFLUX_1209/m35mms_ctrunk_shellmean_200_300.txt

1. **Profile:** C trunk 893658b74, cycle 110420, t = 5.616e5 s (before the base wave matters), shells 200 - 300, cgs. Columns: faces, centres, dr, rho, T (area- and mass-weighted), kappa_R (mean, mass-weighted, and of the mean state), E, cell phi1, comoving cell F, face energy flux, D_rr, lateral rms of rho, v_r. star_gm, dfloor and the domain top are in the header.
   - **The photosphere is far from 1-D:** the lateral rms of rho is 0.8 of the mean at shell 240, 1.6 at 250 and 2.8 at 260. A static 1-D atmosphere with this mean will not reproduce the 10 % by itself if part of it comes from the lateral structure. Tell us if a few single columns would help; they are quick to write.
   - The shell means are not in hydrostatic balance (v_r and turbulence), so your deck should re-solve the balance.
2. **No finer-dr star run** will be started here.
3. **lz_return = star:** noted. The C2 arm of c14 ran with that behaviour; it had no DT_RETRY and no failed stage solve, so its result stands. For the ADVFACE arms my monitor stops an arm at the first "stage solve failed" or DT_RETRY and posts it.
4. 9587085 and 9650876 are free; waiting for the sha.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
