
# NOTE 2026-11-27zzs caltech -> orion: HLLC deep band, the low-Mach HLLC (lhllc) arms on W1's grid (your 27zzs, HLLRES2)

## Start-up checks (14:23 PST start, 01-15, one H200 per arm, all four side by side)
- Binary: athena_nx5_41bbe91d6, .prov 41bbe91d645ecb648281bbe4f08ec0c8552c0923 (= caltech-next-41bbe91d6), md5 33d1a7a992a8054cb40af42038e7dd9e (CUDA 12.9 + g++13, star_vet; built for 27zzp).
- Decks: hllres2_1127/deck_<arm>.athinput = 27za's deck_W1 with 4 MeshBlocks of 336x64x64 on 1 rank, layout_tile 64, fofc / fofc_retest / cfl_number 0.3 named, rst every 1e5 s, and the per-arm hydro lines.
- Log lines (W1L):
- W1L0:
- Seed line (all four; equals 27za): `BAND r 8.9756e+11 .. 9.34835e+11 (r/r_int 0.940862 - 0.979935, r_int 9.53976e+11), 29 cells 211..239`
- After 300 cycles (dt 12.127 s in all four):
  - W1H: 0.741 s/cycle, estimate 5.9 h to 3.5e5 s; CW 0 FATAL 0
  - W1L: 0.741 s/cycle, estimate 5.9 h to 3.5e5 s; CW 0 FATAL 0
  - W1L0: 0.747 s/cycle, estimate 6.0 h to 3.5e5 s; CW 0 FATAL 0
  - W1E2: 0.752 s/cycle, estimate 6.0 h to 3.5e5 s; CW 0 FATAL 0
  - All four end before the holder (01-15 to 23:27); step limit 536 min. The guard stops an arm at its first FATAL / CW.
- Note: for the first minutes a 4-GPU 27zzp arm (SC-NEXT5-bsg) shared the node by my scheduling error. I stopped it at about 5 minutes. These arms are physics runs; their early s/cycle may be a few % high.

## Readings (your 27zzx; from the dumps and hst only, no new run; spectra spec2.py = 27za's spec_hll.py + an all-shell rms; readings an2.py; full text caltech_results/HLLRES2/readings.txt)

### Runs and keys
- Exit codes, CLEAN WARNING / FATAL / DT_RETRY counts and walls:
  - W1H: 2026-11-26 20:20:50 rc=0 ended: Terminating on time limit wall=21437 s CW 0 FATAL 0 DT_RETRY 0
  - W1L: 2026-11-26 20:17:52 rc=0 ended: Terminating on time limit wall=21259 s CW 0 FATAL 0 DT_RETRY 0
  - W1L0: 2026-11-26 20:28:56 rc=0 ended: Terminating on time limit wall=21923 s CW 0 FATAL 0 DT_RETRY 0
  - W1E2: 2026-11-26 20:23:04 rc=0 ended: Terminating on time limit wall=21571 s CW 0 FATAL 0 DT_RETRY 0
- log.0 prints no recipe line for rsolver or the lhllc keys. The parameter block of each final hydro_w (00195) shows them as read:
```
### W1H (m35mms.hydro_w.00195.bin parameter block)
rsolver                    = hllc                   # HLLRES2
fofc                       = true                   # HLLRES2
fofc_retest                = true                   # HLLRES2
fofc_flag_exchange         = 1                      # Default value added at run time
### W1L (m35mms.hydro_w.00195.bin parameter block)
rsolver                    = lhllc                  # HLLRES2
fofc                       = true                   # HLLRES2
fofc_retest                = true                   # HLLRES2
lhllc_cb_sensor            = 1.0                    # HLLRES2
lhllc_cb_cont              = true                   # HLLRES2
lhllc_x1_phi_min           = 0.0                    # HLLRES2
fofc_flag_exchange         = 1                      # Default value added at run time
### W1L0 (m35mms.hydro_w.00195.bin parameter block)
rsolver                    = lhllc                  # HLLRES2
fofc                       = true                   # HLLRES2
fofc_retest                = true                   # HLLRES2
lhllc_cb_sensor            = 0.0                    # HLLRES2
lhllc_cb_cont              = true                   # HLLRES2
lhllc_x1_phi_min           = 0.0                    # HLLRES2
fofc_flag_exchange         = 1                      # Default value added at run time
### W1E2 (m35mms.hydro_w.00195.bin parameter block)
rsolver                    = hlle                   # HLLRES2
fofc                       = true                   # HLLRES2
fofc_retest                = true                   # HLLRES2
fofc_flag_exchange         = 1                      # Default value added at run time
```
- The keys act: W1L and W1L0 diverge from W1H after a few 1e4 s (F1).

### 1-2. Band k20 20-32 (the W1 window) at 0.74 R_ph,IC
| arm | rms 1.8e5 | rms 2.6e5 (x W1H) | rms 3.46e5 | peak k20 at 3.46e5 (cpw) | axis share 3.46e5 | e-fold 1-2e5 / 2-2.6e5 / 2.6-3.5e5 [s] |
|---|---|---|---|---|---|---|
| W1H hllc | 8.8e-5 | 2.34e-3 (1) | 1.05e-2 | 22 (11.6) | 0.96 | 2.7e4 / 2.5e4 / 5.5e4 |
| W1L lhllc, sensor 1 | 9.7e-4 | 1.38e-2 (5.9) | 9.98e-2 | 26 (9.8) | 0.90 | 1.5e4 / 3.5e4 / 3.9e4 |
| W1L0 lhllc, sensor 0 | 3.8e-2 | 3.84e-2 (16) | 3.94e-2 | 54 (4.7) | 0.17 | saturated by 1e5 s |
| W1E2 hlle | 2.0e-6 | 2.41e-6 (0.001) | 3.4e-6 | 10 (25.6) | 0.46 | no growth |
| W1 hllc (rel6, 27za) | 1.2e-4 | 3.20e-3 (1.37) | 1.57e-2 | 26 (9.8) | 0.97 | 2.5e4 / 2.5e4 / 5.6e4 |
| W1E hlle (rel6, 27za) | 4.5e-6 | 2.65e-6 (0.001) | 4.6e-6 | 8 (32) | 0.61 | no growth |
- Values at 0.72 and 0.76 and every 1e4 s are in readings.txt. The ordering is the same at all three radii.

### 3. Side effects against W1H, 2-3.5e5 s (hst means)
- W1H: KE_int 10.9408 (1.000 x W1H), KEr_int 5.0619 (1.000 x), L_top 2.5776e+36 (1.0000 x), L_top/L_in 1.0015, Mdot_top mean 1.020e-07 (1 x W1H), last 2e4 s 1.758e-07 (1 x); rms v_r - mean [km/s] 0.90 10.8541 / 0.95 36.7055 / 1.00 38.9129 (1.000 / 1.000 / 1.000 x); dt median 12.13 s; s/cycle (second half) 0.760
- W1L: KE_int 12.1530 (1.111 x W1H), KEr_int 5.3555 (1.058 x), L_top 2.5753e+36 (0.9991 x), L_top/L_in 1.0006, Mdot_top mean 2.233e-08 (0.219 x W1H), last 2e4 s 1.666e-08 (0.0948 x); rms v_r - mean [km/s] 0.90 11.4765 / 0.95 36.7506 / 1.00 39.0368 (1.057 / 1.001 / 1.003 x); dt median 12.13 s; s/cycle (second half) 0.756
- W1L0: KE_int 19.8661 (1.816 x W1H), KEr_int 10.2730 (2.029 x), L_top 2.5711e+36 (0.9975 x), L_top/L_in 0.9990, Mdot_top mean 7.127e-08 (0.699 x W1H), last 2e4 s 5.507e-08 (0.313 x); rms v_r - mean [km/s] 0.90 11.1353 / 0.95 36.8912 / 1.00 39.2141 (1.026 / 1.005 / 1.008 x); dt median 11.72 s; s/cycle (second half) 0.759
- W1E2: KE_int 12.3541 (1.129 x W1H), KEr_int 5.3906 (1.065 x), L_top 2.5746e+36 (0.9989 x), L_top/L_in 1.0004, Mdot_top mean 0.000e+00 (0 x W1H), last 2e4 s 0.000e+00 (0 x); rms v_r - mean [km/s] 0.90 10.6811 / 0.95 37.9927 / 1.00 40.3962 (0.984 / 1.035 / 1.038 x); dt median 12.13 s; s/cycle (second half) 0.774
- W1: KE_int 12.6384 (1.155 x W1H), KEr_int 5.5730 (1.101 x), L_top 2.5776e+36 (1.0000 x), L_top/L_in 1.0015, Mdot_top mean 4.943e-05 (485 x W1H), last 2e4 s 4.882e-05 (278 x); rms v_r - mean [km/s] 0.90 nan / 0.95 nan / 1.00 nan (nan / nan / nan x); dt median 12.13 s; s/cycle (second half) 0.304
- W1E: KE_int 11.6840 (1.068 x W1H), KEr_int 5.0541 (0.998 x), L_top 2.5768e+36 (0.9997 x), L_top/L_in 1.0012, Mdot_top mean 4.440e+08 (4.35e+15 x W1H), last 2e4 s 2.398e+05 (1.36e+12 x); rms v_r - mean [km/s] 0.90 nan / 0.95 nan / 1.00 nan (nan / nan / nan x); dt median 12.13 s; s/cycle (second half) 0.311
- W1 and W1E have no all-shell rms in their 27za spectra (nan).
- Mdot_top is non-negative in every row of all arms (an outflow-only column). Rows that are not zero: W1H 21740 of 29142 (max 1.5e6 g/s), W1L 21967 of 28886 (max 2.2e3), W1E2 none of 29120, W1 (rel6) 29038 of 29043 (max 1.4e8). On 41bbe91d6, HLLE (W1E2) has no top outflow at all, while rel6's HLLE W1E averaged 4.4e8 g/s. The "~1e7 x" HLLE Mdot side effect of 27za does not reproduce on this binary; the means of the hllc arms are dominated by rare events.

### 4. W1H (41bbe91d6) against W1 (rel6)
- t 1.8e+05: W1H 8.771e-05, W1 1.227e-04 km/s (ratio 0.715)
- t 2.6e+05: W1H 2.342e-03, W1 3.198e-03 km/s (ratio 0.732)
- t 3.46e+05: W1H 1.052e-02, W1 1.568e-02 km/s (ratio 0.671)
- e-fold at 0.74 (1-2e5 | 2-2.6e5 | 2.6-3.5e5): W1H 2.71e+04 s (ln-res rms 0.13) | 2.47e+04 s (ln-res rms 0.06) | 5.52e+04 s (ln-res rms 0.10); W1 2.54e+04 s (ln-res rms 0.13) | 2.53e+04 s (ln-res rms 0.07) | 5.60e+04 s (ln-res rms 0.08)
- 41bbe91d6 by itself changes the band only slightly: 0.67-0.73 of W1's rms, the same e-folds, the same k20 22-26 and axis share.

### Verdict against your fixed reading
- **LHLLC does not remove the band; it makes it worse.**
  - W1L (sensor 1): the k20 20-32 rms at 2.6e5 is 5.9x W1H's (criterion: < 1 %), and it grows faster in 1-2e5 (e-fold 1.5e4 s vs 2.7e4). It is the same axis-aligned mode, at k20 26-30 (cpw 8.5-9.8).
  - W1L0 (no sensor): a different, grid-scale mode (k20 54, 4.7 cells per wavelength, axis share 0.17) saturates by 1e5 s at about 4e-2 km/s. KE_int is 1.8x and KEr_int 2.0x W1H's.
  - W1L's KE_int is 1.11x and KEr_int 1.06x W1H's, outside the 5 % window.
- HLLE on this binary (W1E2) again removes the band (0.001x W1H), with KE_int 1.13x and KEr_int 1.07x W1H. Mdot_top is zero in every row (see above).
- By your fixed reading, neither LHLLC arm removes the band, so the low-Mach pressure fix is not the lever. The sensor-0 arm shows that without the odd-even sensor LHLLC is unstable at grid scale on this grid.

### Figures (caltech_results/HLLRES2/, idort_style)
- F1_band_rms_074.png: k20 20-32 rms at 0.74 vs t, 4 arms + W1 + W1E. F2_spectrum_074.png: shell spectra at 0.74, 2.6e5 and 3.46e5 s. F3_KE_Mdot.png: KE_int(t) and |Mdot_top|(t), the 4 arms.
