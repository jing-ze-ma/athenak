# Pass A: t9l62 rst cycle 5986 -> 6006, 4 H200, prod srun/modules, no tool
| arm | binary | md5 | rc | main s | s/cycle 5991-6006 | ratio vs arm 1 | CW | FATAL | DT_RETRY lines | Picard mean (user col 22) | vceil_phi cycle lines | ClosureRedo/redo lines | CLEAN it sum / (sum) sum, 5991-6006 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | C3 9c640f52d LB0 | fb35a70d | 0 | 92.7 | 4.6250 | 1.000 | 0 | 0 | 0 | 0 | 0 | 3 | 45 / 324 |
| 2 | C4.4 b104adbfb LB2 | 387645af | 0 | 101.4 | 5.0794 | 1.098 | 0 | 0 | 0 | 0 | 0 | 3 | 32 / 317 |
| 3 | C4.4 LB2 + hrflux_pass_contract=false | 387645af | 0 | 104.2 | 5.1945 | 1.123 | 0 | 0 | 0 | 0 | 0 | 3 | 43 / 319 |
| 4 | C4.4 LB2 + time/dt_retry=false | 387645af | 0 | 102.2 | 5.1325 | 1.110 | 0 | 0 | 0 | 0 | 0 | 3 | 32 / 317 |
| 5 | C4.1 49ee89997 LB0 | 45327bd1 | 0 | 87.8 | 4.3941 | 0.950 | 0 | 0 | 0 | 0 | 0 | 3 | 32 / 317 |
| 6 | C4.2.1 ab53033cd LB0 | a7b6281f | 0 | 101.6 | 5.0868 | 1.100 | 0 | 0 | 0 | 0 | 0 | 3 | 32 / 317 |
| 7 | C4.4-nospeedc 81ba536dd LB2 (DIAG) | 5ae3e6d2 | 0 | 87.8 | 4.3898 | 0.949 | 0 | 0 | 0 | 0 | 0 | 3 | 32 / 317 |
| 8 | CPROD 10602d5d2 LB2 | bed74116 | 0 | 66.5 | 3.3483 | 0.724 | 0 | 0 | 0 | 0 | 0 | 3 | 32 / 317 |

# Pass B arm 1 (C3 9c640f52d LB0): kernel timer, rank 0; top 20 by total time (kernels and regions)
| kind | name | type | calls | total s | s/call |
|---|---|---|---|---|---|
| K | vet_vgd_shell_int | (ParFor) | 37120 | 28.9480 | 7.800e-04 |
| K | Kokkos::ViewCopy-4D | (ParFor) | 813 | 4.8963 | 6.023e-03 |
| K | cln_rhsaf | (ParFor) | 420 | 4.7344 | 1.127e-02 |
| K | vet_vgd_shell_edge | (ParFor) | 37120 | 4.3999 | 1.190e-04 |
| K | vet_vgd_ring | (ParFor) | 37360 | 3.6646 | 9.800e-05 |
| K | cln_hrcf | (ParFor) | 140 | 3.5961 | 2.569e-02 |
| K | cln_drag | (ParFor) | 200 | 3.4550 | 1.727e-02 |
| K | cln_gd | (ParFor) | 40 | 2.6848 | 6.712e-02 |
| K | cln_pcr2 | (ParFor) | 4920 | 1.9670 | 4.000e-04 |
| K | cln_gd_fs | (ParFor) | 40 | 1.7942 | 4.485e-02 |
| K | cln_cslat | (ParFor) | 560 | 1.7771 | 3.173e-03 |
| K | cln_pcsetup | (ParFor) | 100 | 1.5030 | 1.503e-02 |
| K | star_grav_fws_x | (ParFor) | 40 | 1.1942 | 2.986e-02 |
| K | cln_hrbooks | (ParRed) | 800 | 1.0754 | 1.344e-03 |
| K | cln_rhs | (ParFor) | 140 | 1.0043 | 7.174e-03 |
| K | cln_apply_st | (ParFor) | 1020 | 0.8426 | 8.260e-04 |
| K | cln_wbcell | (ParFor) | 40 | 0.7713 | 1.928e-02 |
| K | cln_hrff | (ParFor) | 120 | 0.7211 | 6.009e-03 |
| K | cls_restrict | (ParFor) | 1640 | 0.6901 | 4.210e-04 |
| K | cln_fwc | (ParFor) | 300 | 0.5303 | 1.768e-03 |
labelled kernels/regions in arm 1:
  vet_vgd_shell_int: vet_vgd_shell_int calls 37120 total 28.9480 s
  vet_vgd_shell_edge: vet_vgd_shell_edge calls 37120 total 4.3999 s
  vet_vgd_shell_xff: not present
  vet_vgd_shell_bin: not present
  vcap: not present
  vcap_xi: not present
  hydro_am_bflx: hydro_am_bflx calls 40 total 0.0014 s
  dfl_f1: dfl_f1 calls 40 total 0.0287 s
  dfl_f2: dfl_f2 calls 40 total 0.0368 s
  dfl_f3: dfl_f3 calls 40 total 0.0378 s
  cln_clositer: cln_clositer calls 20 total 0.0077 s
  dtr:: not present
  dtrh:: not present

# Pass B arm 2 (C4.4 b104adbfb LB2): kernel timer, rank 0; top 20 by total time (kernels and regions)
| kind | name | type | calls | total s | s/call |
|---|---|---|---|---|---|
| K | vet_vgd_shell_int | (ParFor) | 37120 | 41.6740 | 1.123e-03 |
| K | vet_vgd_shell_edge | (ParFor) | 37120 | 5.4801 | 1.480e-04 |
| K | Kokkos::ViewCopy-4D | (ParFor) | 813 | 4.8701 | 5.990e-03 |
| K | cln_rhsaf | (ParFor) | 369 | 4.1576 | 1.127e-02 |
| K | vet_vgd_ring | (ParFor) | 37360 | 3.6770 | 9.800e-05 |
| K | cln_hrcf | (ParFor) | 123 | 3.1987 | 2.601e-02 |
| K | cln_drag | (ParFor) | 166 | 2.9068 | 1.751e-02 |
| K | cln_pcr2 | (ParFor) | 4860 | 1.9429 | 4.000e-04 |
| K | cln_cslat | (ParFor) | 492 | 1.5618 | 3.174e-03 |
| K | cln_gd | (ParFor) | 20 | 1.3443 | 6.721e-02 |
| K | cln_pcsetup | (ParFor) | 83 | 1.2436 | 1.498e-02 |
| K | star_grav_fws_x | (ParFor) | 40 | 1.1951 | 2.988e-02 |
| K | cln_hrbooks | (ParRed) | 800 | 1.0753 | 1.344e-03 |
| K | cln_gd_fs | (ParFor) | 20 | 0.8967 | 4.483e-02 |
| K | cln_rhs | (ParFor) | 123 | 0.8734 | 7.100e-03 |
| K | cln_apply_st | (ParFor) | 976 | 0.8061 | 8.260e-04 |
| K | cln_wbcell | (ParFor) | 40 | 0.7657 | 1.914e-02 |
| K | cln_hrff | (ParFor) | 120 | 0.7180 | 5.983e-03 |
| K | cls_restrict | (ParFor) | 1620 | 0.6815 | 4.210e-04 |
| K | vet_hr_tds1 | (ParRed) | 20 | 0.5889 | 2.945e-02 |
labelled kernels/regions in arm 2:
  vet_vgd_shell_int: vet_vgd_shell_int calls 37120 total 41.6740 s
  vet_vgd_shell_edge: vet_vgd_shell_edge calls 37120 total 5.4801 s
  vet_vgd_shell_xff: not present
  vet_vgd_shell_bin: not present
  vcap: vcap calls 40 total 0.0095 s; Kokkos::View::initialization [vcap_a] via memset calls 1 total 0.0001 s
  vcap_xi: not present
  hydro_am_bflx: hydro_am_bflx calls 40 total 0.0014 s
  dfl_f1: dfl_f1 calls 40 total 0.0236 s
  dfl_f2: dfl_f2 calls 40 total 0.0233 s
  dfl_f3: dfl_f3 calls 40 total 0.0235 s
  cln_clositer: cln_clositer calls 40 total 0.0162 s
  dtr:: not present
  dtrh:: not present

# Pass B arm 6 (C4.2.1 ab53033cd LB0): kernel timer, rank 0; top 20 by total time (kernels and regions)
| kind | name | type | calls | total s | s/call |
|---|---|---|---|---|---|
| K | vet_vgd_shell_int | (ParFor) | 37120 | 41.8234 | 1.127e-03 |
| K | vet_vgd_shell_edge | (ParFor) | 37120 | 5.4767 | 1.480e-04 |
| K | Kokkos::ViewCopy-4D | (ParFor) | 813 | 4.7443 | 5.836e-03 |
| K | cln_rhsaf | (ParFor) | 369 | 4.1421 | 1.123e-02 |
| K | vet_vgd_ring | (ParFor) | 37360 | 3.6750 | 9.800e-05 |
| K | cln_hrcf | (ParFor) | 123 | 3.1920 | 2.595e-02 |
| K | cln_drag | (ParFor) | 166 | 2.8719 | 1.730e-02 |
| K | cln_pcr2 | (ParFor) | 4860 | 1.9418 | 4.000e-04 |
| K | cln_cslat | (ParFor) | 492 | 1.5616 | 3.174e-03 |
| K | cln_gd | (ParFor) | 20 | 1.3492 | 6.746e-02 |
| K | cln_pcsetup | (ParFor) | 83 | 1.2427 | 1.497e-02 |
| K | star_grav_fws_x | (ParFor) | 40 | 1.1945 | 2.986e-02 |
| K | cln_hrbooks | (ParRed) | 800 | 1.0753 | 1.344e-03 |
| K | cln_gd_fs | (ParFor) | 20 | 0.8961 | 4.480e-02 |
| K | cln_rhs | (ParFor) | 123 | 0.8782 | 7.140e-03 |
| K | cln_apply_st | (ParFor) | 976 | 0.8059 | 8.260e-04 |
| K | cln_wbcell | (ParFor) | 40 | 0.7619 | 1.905e-02 |
| K | cln_hrff | (ParFor) | 120 | 0.7179 | 5.982e-03 |
| K | cls_restrict | (ParFor) | 1620 | 0.6813 | 4.210e-04 |
| K | vet_hr_tds1 | (ParRed) | 20 | 0.5888 | 2.944e-02 |
labelled kernels/regions in arm 6:
  vet_vgd_shell_int: vet_vgd_shell_int calls 37120 total 41.8234 s
  vet_vgd_shell_edge: vet_vgd_shell_edge calls 37120 total 5.4767 s
  vet_vgd_shell_xff: not present
  vet_vgd_shell_bin: not present
  vcap: vcap calls 40 total 0.0095 s; Kokkos::View::initialization [vcap_a] via memset calls 1 total 0.0001 s
  vcap_xi: not present
  hydro_am_bflx: hydro_am_bflx calls 40 total 0.0017 s
  dfl_f1: dfl_f1 calls 40 total 0.0236 s
  dfl_f2: dfl_f2 calls 40 total 0.0341 s
  dfl_f3: dfl_f3 calls 40 total 0.0343 s
  cln_clositer: cln_clositer calls 40 total 0.0162 s
  dtr:: not present
  dtrh:: not present

# Pass B arm 7 (C4.4-nospeedc 81ba536dd LB2 (DIAG)): kernel timer, rank 0; top 20 by total time (kernels and regions)
| kind | name | type | calls | total s | s/call |
|---|---|---|---|---|---|
| K | vet_vgd_shell_int | (ParFor) | 37120 | 28.9473 | 7.800e-04 |
| K | Kokkos::ViewCopy-4D | (ParFor) | 813 | 4.7876 | 5.889e-03 |
| K | vet_vgd_shell_edge | (ParFor) | 37120 | 4.3968 | 1.180e-04 |
| K | cln_rhsaf | (ParFor) | 369 | 4.1473 | 1.124e-02 |
| K | vet_vgd_ring | (ParFor) | 37360 | 3.6626 | 9.800e-05 |
| K | cln_hrcf | (ParFor) | 123 | 3.1927 | 2.596e-02 |
| K | cln_drag | (ParFor) | 166 | 2.9029 | 1.749e-02 |
| K | cln_pcr2 | (ParFor) | 4860 | 1.9424 | 4.000e-04 |
| K | cln_cslat | (ParFor) | 492 | 1.5615 | 3.174e-03 |
| K | cln_gd | (ParFor) | 20 | 1.3425 | 6.712e-02 |
| K | cln_pcsetup | (ParFor) | 83 | 1.2479 | 1.503e-02 |
| K | star_grav_fws_x | (ParFor) | 40 | 1.1934 | 2.984e-02 |
| K | cln_hrbooks | (ParRed) | 800 | 1.0753 | 1.344e-03 |
| K | cln_gd_fs | (ParFor) | 20 | 0.8948 | 4.474e-02 |
| K | cln_rhs | (ParFor) | 123 | 0.8824 | 7.174e-03 |
| K | cln_apply_st | (ParFor) | 976 | 0.8059 | 8.260e-04 |
| K | cln_wbcell | (ParFor) | 40 | 0.7729 | 1.932e-02 |
| K | cln_hrff | (ParFor) | 120 | 0.7145 | 5.954e-03 |
| K | cls_restrict | (ParFor) | 1620 | 0.6814 | 4.210e-04 |
| K | vet_hr_tds1 | (ParRed) | 20 | 0.5887 | 2.944e-02 |
labelled kernels/regions in arm 7:
  vet_vgd_shell_int: vet_vgd_shell_int calls 37120 total 28.9473 s
  vet_vgd_shell_edge: vet_vgd_shell_edge calls 37120 total 4.3968 s
  vet_vgd_shell_xff: not present
  vet_vgd_shell_bin: not present
  vcap: vcap calls 40 total 0.0095 s; Kokkos::View::initialization [vcap_a] via memset calls 1 total 0.0001 s
  vcap_xi: not present
  hydro_am_bflx: hydro_am_bflx calls 40 total 0.0016 s
  dfl_f1: dfl_f1 calls 40 total 0.0236 s
  dfl_f2: dfl_f2 calls 40 total 0.0233 s
  dfl_f3: dfl_f3 calls 40 total 0.0235 s
  cln_clositer: cln_clositer calls 40 total 0.0162 s
  dtr:: not present
  dtrh:: not present

# arm 2 minus arm 1 (kernels+regions by name): 10 largest increases of total s
| name | arm1 total s (calls) | arm2 total s (calls) | delta s |
|---|---|---|---|
| K: vet_vgd_shell_int | 28.9480 (37120) | 41.6740 (37120) | +12.7259 |
| K: vet_vgd_shell_edge | 4.3999 (37120) | 5.4801 (37120) | +1.0802 |
| K: vet_hr_tds1 | 0.3636 (20) | 0.5889 (20) | +0.2254 |
| K: vet_t2_ffct_e | - | 0.0218 (14) | +0.0218 |
| K: vet_vgd_shell | 0.0582 (80) | 0.0745 (80) | +0.0162 |
| K: vet_vgd_ring | 3.6646 (37360) | 3.6770 (37360) | +0.0124 |
| K: vet_vgd_hl_pack | 0.4127 (37160) | 0.4230 (37160) | +0.0103 |
| K: vcap | - | 0.0095 (40) | +0.0095 |
| K: HistSums_row | 0.0840 (20) | 0.0933 (20) | +0.0093 |
| K: vet_t2_ffct_r | 0.0616 (40) | 0.0702 (60) | +0.0086 |
