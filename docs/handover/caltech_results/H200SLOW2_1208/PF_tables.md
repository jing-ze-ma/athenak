# Pass A (no tool): main s / steady s/cyc (after 5 cycles) / rc-CW-FATAL; ratio = steady vs P1; hst = hydro+user bitwise vs P1
| run | P1 (prefetch 1) | P0 (0, as C3) | P2 (2, upwind only) | P0/P1 | P2/P1 | hst P0 vs P1 | hst P2 vs P1 | Pass B shell_int s/call P1 / P0 / P2 | Pass B shell_edge s/call P1 / P0 / P2 |
|---|---|---|---|---|---|---|---|---|---|
| 1: t9l62 rst 5986 -> 6006 (4 H200) | 66.1 / 3.3194 / 0-0-0 | 68.2 / 3.4250 / 0-0-0 | 65.4 / 3.2741 / 0-0-0 | 1.032 | 0.986 | SAME | SAME | 3.630e-04 / 4.170e-04 / 3.610e-04 | 6.300e-05 / 6.900e-05 / 6.600e-05 |
| 2: m35mms rst 26465 -> 26485 (4 H200) | 25.0 / 1.2028 / 0-0-0 | 24.8 / 1.1953 / 0-0-0 | 24.9 / 1.2049 / 0-0-0 | 0.994 | 1.002 | SAME | SAME | - / - / - | - / - / - |
| 3: bsg_sp fresh 30 cyc (1 H200) | 139.0 / 4.2497 / 0-0-0 | 141.8 / 4.3469 / 0-0-0 | 136.8 / 4.1642 / 0-0-0 | 1.023 | 0.980 | SAME | SAME | - / - / - | - / - / - |
| 4: m35mms fresh 30 cyc (1 H200) | 162.0 / 5.5653 / 0-0-0 | 156.1 / 5.3265 / 0-0-0 | 156.1 / 5.3356 / 0-0-0 | 0.957 | 0.959 | SAME | SAME | - / - / - | - / - / - |

# Pass B run 1 (t9l62 rst 5986 -> 6006 (4 H200)) arm P1: kernel timer rank 0
vet_vgd_shell_int: calls 37120 total 13.4671 s per call 3.630e-04 s
vet_vgd_shell_edge: calls 37120 total 2.3545 s per call 6.300e-05 s
| kernel | calls | total s | s/call |
|---|---|---|---|
| vet_vgd_shell_int | 37120 | 13.4671 | 3.630e-04 |
| Kokkos::ViewCopy-4D | 813 | 4.7669 | 5.863e-03 |
| vet_vgd_ring | 37360 | 3.6639 | 9.800e-05 |
| cln_hrcf | 123 | 3.2972 | 2.681e-02 |
| cln_drag | 166 | 2.8218 | 1.700e-02 |
| cln_rhsaf | 369 | 2.5116 | 6.807e-03 |
| vet_vgd_shell_edge | 37120 | 2.3545 | 6.300e-05 |
| cln_pcr2 | 4860 | 1.9408 | 3.990e-04 |
| cln_gd | 20 | 1.5714 | 7.857e-02 |
| star_grav_fws_x | 40 | 1.1946 | 2.986e-02 |
Pass B hst vs Pass B P1: -

# Pass B run 1 (t9l62 rst 5986 -> 6006 (4 H200)) arm P0: kernel timer rank 0
vet_vgd_shell_int: calls 37120 total 15.4611 s per call 4.170e-04 s
vet_vgd_shell_edge: calls 37120 total 2.5509 s per call 6.900e-05 s
| kernel | calls | total s | s/call |
|---|---|---|---|
| vet_vgd_shell_int | 37120 | 15.4611 | 4.170e-04 |
| Kokkos::ViewCopy-4D | 813 | 5.0481 | 6.209e-03 |
| vet_vgd_ring | 37360 | 3.6636 | 9.800e-05 |
| cln_hrcf | 123 | 3.2984 | 2.682e-02 |
| cln_drag | 166 | 2.9728 | 1.791e-02 |
| vet_vgd_shell_edge | 37120 | 2.5509 | 6.900e-05 |
| cln_rhsaf | 369 | 2.4476 | 6.633e-03 |
| cln_pcr2 | 4860 | 1.9408 | 3.990e-04 |
| cln_gd | 20 | 1.5546 | 7.773e-02 |
| star_grav_fws_x | 40 | 1.1937 | 2.984e-02 |
Pass B hst vs Pass B P1: SAME

# Pass B run 1 (t9l62 rst 5986 -> 6006 (4 H200)) arm P2: kernel timer rank 0
vet_vgd_shell_int: calls 37120 total 13.3997 s per call 3.610e-04 s
vet_vgd_shell_edge: calls 37120 total 2.4426 s per call 6.600e-05 s
| kernel | calls | total s | s/call |
|---|---|---|---|
| vet_vgd_shell_int | 37120 | 13.3997 | 3.610e-04 |
| Kokkos::ViewCopy-4D | 813 | 4.8263 | 5.936e-03 |
| vet_vgd_ring | 37360 | 3.6648 | 9.800e-05 |
| cln_hrcf | 123 | 3.2963 | 2.680e-02 |
| cln_drag | 166 | 2.9973 | 1.806e-02 |
| cln_rhsaf | 369 | 2.5589 | 6.935e-03 |
| vet_vgd_shell_edge | 37120 | 2.4426 | 6.600e-05 |
| cln_pcr2 | 4860 | 1.9407 | 3.990e-04 |
| cln_gd | 20 | 1.5587 | 7.793e-02 |
| star_grav_fws_x | 40 | 1.1917 | 2.979e-02 |
Pass B hst vs Pass B P1: SAME

# Pass B run 3 (bsg_sp fresh 30 cyc (1 H200)) arm P1: kernel timer rank 0
| kernel | calls | total s | s/call |
|---|---|---|---|
| vet_vgd_shell | 17320 | 13.1650 | 7.600e-04 |
| cln_pcr2 | 33138 | 10.5243 | 3.180e-04 |
| cln_hrcf | 219 | 6.1861 | 2.825e-02 |
| cln_drag | 291 | 5.0667 | 1.741e-02 |
| cln_rhsaf | 657 | 4.8667 | 7.407e-03 |
| cls_restrict | 11046 | 4.5574 | 4.130e-04 |
| cln_apply_st | 5833 | 4.1507 | 7.120e-04 |
| cln_gd | 47 | 3.6324 | 7.729e-02 |
| Kokkos::View::initialization [] via memset | 857 | 2.4473 | 2.856e-03 |
| cln_gd_fs | 47 | 2.0712 | 4.407e-02 |
Pass B hst vs Pass B P1: -

# Pass B run 3 (bsg_sp fresh 30 cyc (1 H200)) arm P0: kernel timer rank 0
| kernel | calls | total s | s/call |
|---|---|---|---|
| vet_vgd_shell | 17320 | 14.5069 | 8.380e-04 |
| cln_pcr2 | 33138 | 10.5258 | 3.180e-04 |
| cln_hrcf | 219 | 6.1919 | 2.827e-02 |
| cln_drag | 291 | 5.2226 | 1.795e-02 |
| cln_rhsaf | 657 | 4.8851 | 7.436e-03 |
| cls_restrict | 11046 | 4.5574 | 4.130e-04 |
| cln_apply_st | 5833 | 4.1510 | 7.120e-04 |
| cln_gd | 47 | 3.6420 | 7.749e-02 |
| Kokkos::View::initialization [] via memset | 857 | 2.2041 | 2.572e-03 |
| cln_gd_fs | 47 | 2.0793 | 4.424e-02 |
Pass B hst vs Pass B P1: SAME

# Pass B run 3 (bsg_sp fresh 30 cyc (1 H200)) arm P2: kernel timer rank 0
| kernel | calls | total s | s/call |
|---|---|---|---|
| vet_vgd_shell | 17320 | 12.6538 | 7.310e-04 |
| cln_pcr2 | 33138 | 10.5250 | 3.180e-04 |
| cln_hrcf | 219 | 6.1841 | 2.824e-02 |
| cln_drag | 291 | 5.1497 | 1.770e-02 |
| cln_rhsaf | 657 | 4.8491 | 7.381e-03 |
| cls_restrict | 11046 | 4.5572 | 4.130e-04 |
| cln_apply_st | 5833 | 4.1511 | 7.120e-04 |
| cln_gd | 47 | 3.6331 | 7.730e-02 |
| Kokkos::View::initialization [] via memset | 857 | 2.2851 | 2.666e-03 |
| cln_gd_fs | 47 | 2.0719 | 4.408e-02 |
Pass B hst vs Pass B P1: SAME
