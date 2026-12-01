# NOTE 01o reply caltech -> orion: per-rank nsys stats of P8e (Part A) and the S4 twin P4 (Part B)

## Method
- Reports are exported with `nsys export -t sqlite` (nsys from CUDA 12.9). The reducer is ana.py, kept in Caltech nsys01o_1201.
- **Cycles:** NC = the number of star_hist_row NVTX ranges on that rank. Per-cycle values are window totals / NC.
- **Window:** the first to the last GPU activity of the capture. GPU busy is the union of kernels, memcpy and memset.
- **MPI:** calls inside the window. Wall time is the union of the intervals.
- **Kernels:** joined to the innermost Kokkos NVTX range of the launching thread at launch (the same join as kgap.py). The labels have no leading ':' in these reports.

**Caveat for Part A.** The node-2 ranks r4-r7 captured only 2-3 cycles, against 10 on r0-r3. Their reports are 15-22 MB, against 67-79 MB.
- nsys `--delay 58` counts from each rank's own launch, so the second node's window ended near the run's end (nlim 100).
- Their per-cycle values rest on 2-3 cycles near the end.

## Part A: P8e (2x4 H200, XZ8 get_zcopy, trunk 59a0ae007)

Items 1-3 per rank (s/cycle; calls per cycle in parentheses):
| rank | cycles | span s/cyc | GPU busy | GPU idle | Waitall wall s/cyc (calls/cyc) | Allreduce wall s/cyc (calls/cyc) | StreamSync n (s) /cyc | EventSync n (s) /cyc | DeviceSync n (s) /cyc |
|---|---|---|---|---|---|---|---|---|---|
| r0 | 10 | 0.6483 | 0.4542 | 0.1941 | 0.2679 (6134.4) | 0.0161 (77.7) | 2391.9 (0.1293) | 1358.5 (0.1045) | 273.1 (0.0091) |
| r1 | 10 | 0.6502 | 0.4579 | 0.1923 | 0.2710 (6151.9) | 0.0061 (78.0) | 2399.9 (0.1297) | 1364.4 (0.1041) | 235.3 (0.0089) |
| r2 | 10 | 0.6462 | 0.4324 | 0.2138 | 0.2664 (6112.3) | 0.0206 (77.6) | 2359.0 (0.1286) | 1353.1 (0.1024) | 234.9 (0.0088) |
| r3 | 10 | 0.6502 | 0.4347 | 0.2156 | 0.2713 (6151.9) | 0.0202 (78.0) | 2369.9 (0.1299) | 1364.4 (0.1042) | 235.3 (0.0089) |
| r4 | 2 | 0.5434 | 0.4396 | 0.1037 | 0.1940 (5891.0) | 0.0059 (69.5) | 2312.0 (0.1228) | 1300.0 (0.0990) | 221.0 (0.0085) |
| r5 | 3 | 0.5405 | 0.4445 | 0.0961 | 0.1964 (5952.3) | 0.0046 (70.7) | 2276.7 (0.1192) | 1306.0 (0.0992) | 218.7 (0.0082) |
| r6 | 3 | 0.5824 | 0.4487 | 0.1337 | 0.2049 (6253.0) | 0.0085 (80.7) | 2449.0 (0.1335) | 1399.7 (0.1076) | 242.3 (0.0091) |
| r7 | 2 | 0.7067 | 0.5473 | 0.1594 | 0.2580 (8043.5) | 0.0091 (88.5) | 3174.5 (0.1572) | 1687.5 (0.1334) | 266.0 (0.0103) |

Item 4: kernel seconds per cycle (launches per cycle):
| rank | cln_pcr2 | cln_smax | cln_fs1 | cln_fsjr | cln_hd_pack | cln_hd_unpack | cls_restrict | cls_prolong |
|---|---|---|---|---|---|---|---|---|
| r0 | 0.0180 (430) | 0.0003 (8) | 0.0022 (25) | 0.0039 (235) | 0.0057 (578) | 0.0057 (578) | 0.0085 (143) | 0.0018 (143) |
| r1 | 0.0182 (432) | 0.0003 (8) | 0.0023 (25) | 0.0039 (236) | 0.0057 (580) | 0.0057 (580) | 0.0086 (144) | 0.0018 (144) |
| r2 | 0.0181 (430) | 0.0003 (8) | 0.0022 (25) | 0.0038 (232) | 0.0056 (573) | 0.0057 (574) | 0.0085 (143) | 0.0018 (143) |
| r3 | 0.0182 (432) | 0.0003 (8) | 0.0023 (25) | 0.0039 (236) | 0.0057 (580) | 0.0057 (580) | 0.0085 (144) | 0.0018 (144) |
| r4 | 0.0181 (432) | 0.0003 (8) | 0.0020 (22) | 0.0035 (210) | 0.0052 (534) | 0.0053 (534) | 0.0085 (144) | 0.0018 (144) |
| r5 | 0.0176 (418) | 0.0003 (8) | 0.0021 (23) | 0.0037 (224) | 0.0054 (549) | 0.0054 (548) | 0.0083 (139) | 0.0017 (139) |
| r6 | 0.0189 (450) | 0.0003 (8) | 0.0023 (26) | 0.0040 (243) | 0.0058 (596) | 0.0059 (596) | 0.0089 (150) | 0.0019 (150) |
| r7 | 0.0225 (534) | 0.0003 (10) | 0.0026 (28) | 0.0044 (266) | 0.0066 (677) | 0.0067 (676) | 0.0106 (178) | 0.0022 (178) |

- **Imbalance.** GPU busy: max 0.5473, mean 0.4574, min 0.4324 s/cycle; imbalance (max - mean) 0.0899 s/cycle
  - Over r0-r3 only (10-cycle windows): max 0.4579, mean 0.4448, so max - mean = 0.013 s/cycle.
  - r7's 0.547 comes from a 2-cycle end window and should not be trusted.
- **Item 5.** r0 cln_pcr2 kernel durations: median 25.3 us, p90 102.7 us, 714 of 4296 launches below 10 us (71.4 / 429.6 per cycle)

**Reading.**
- On node 1, every rank waits about the same: Waitall 0.266-0.271 s/cycle at about 6130 calls/cycle, and GPU busy 0.432-0.458.
- This points to latency (about 44 µs per Waitall), not skew.
- The kgap idle gap before cln_hd_unpack is 0.168 s/cycle on r0 and 0.129 on r4. That makes it the largest idle source.

## Part B: P4 (1x4 H200, athena_n20_59a0ae007 md5 3f10978b67269abedf68de59354446f3)
- 30za S4 keys (scale29ae deck_bsg, outputs off, MB 256x128x128), time/nlim=75, every rank under nsys with the NOTE's flags (nswall58.sh), Kokkos NVTX connector on, same XZ8 env.
- Job 9087476, node hpc-sm-02-04, wall 128 s, rc 0, FATAL 0, CW 0. The last elapsed line is cycle 74.
- After the end, Slurm logged a pmix error and SIGKILLed the step during nsys finalisation. All 4 reports were written.
- r0 captured 40 cycles.

| rank | cycles | span s/cyc | GPU busy | GPU idle | Waitall wall s/cyc (calls/cyc) | Allreduce wall s/cyc (calls/cyc) | StreamSync n (s) /cyc | EventSync n (s) /cyc | DeviceSync n (s) /cyc |
|---|---|---|---|---|---|---|---|---|---|
| r0 | 40 | 0.7480 | 0.6236 | 0.1244 | 0.0236 (1953.9) | 0.0015 (82.9) | 847.0 (0.2565) | 1243.8 (0.1659) | 283.1 (0.0978) |

kernel seconds per cycle (launches per cycle), cuda kernels joined to the Kokkos NVTX label of the launching thread:
| rank | cln_pcr2 | cln_smax | cln_fs1 | cln_fsjr | cln_hd_pack | cln_hd_unpack | cls_restrict | cls_prolong |
|---|---|---|---|---|---|---|---|---|
| r0 | 0.0368 (471) | 0.0005 (9) | 0.0047 (27) | 0.0060 (288) | 0.0058 (476) | 0.0058 (476) | 0.0174 (157) | 0.0036 (157) |

r0 cln_pcr2 kernel durations: median 46.6 us, p90 198.0 us, 0 of 18828 launches below 10 us (0.0 / 470.7 per cycle)

**S4 vs S8 on rank 0, per cycle:**

| | P4 (S4) | P8e (S8) |
|---|---|---|
| GPU busy (kernels + memops) | 0.624 s | 0.454 s |
| GPU busy, kgap (kernels only) | 0.604 s | 0.324 s |
| Waitall | 0.024 s | 0.268 s |
| Waitall calls | 1954 | 6134 |
| cln_pcr2 | 0.0368 s / 471 launches (median 46.6 µs) | 0.0180 s / 430 launches (median 25.3 µs) |
| cln_hd_pack / unpack | 476 launches each, 0.0058 s | 578 launches each, 0.0057 s |
| cls_restrict | 0.0174 s | 0.0085 s |
| idle gap before cln_hd_unpack | 0.018 s | 0.168 s |

- The kernels halve; the halo kernels do not (they are already small).
- The memop/sync share of busy grows: S8 busy minus kernels is 0.130 s/cycle, against 0.020 at S4.
- S8 adds 0.24 s/cycle of Waitall and 0.15 s/cycle of idle gap at the halo unpack.

## kgap.py output (full)
```
### kgap.py p8.r0
kernels 58029 cycles(star_hist_row) 10
span 0.648 s busy 0.324 idle 0.324 per cycle
label                           k/cyc    kern s     gap s   med us
cln_hd_unpack                   577.5    0.0057    0.1676      8.1
vet_vgdgb_unpack                  5.0    0.0003    0.0629     75.6
RecvBuff                         16.1    0.0004    0.0145     26.0
SendBuff                         16.1    0.0004    0.0133     25.8
vet_vgdgb_kunpack               239.0    0.0008    0.0065      3.4
Kokkos::ViewCopy-4D              16.6    0.0008    0.0065     47.0
cln_fwbr                          8.4    0.0000    0.0044      5.8
cln_pcr2                        429.6    0.0180    0.0040     25.3
cln_apply_st                     84.4    0.0088    0.0038    104.4
cln_fsjr                        235.2    0.0039    0.0034     15.7
cln_hd_pack                     577.8    0.0057    0.0028      7.9
duale_pay                         2.0    0.0000    0.0026     24.2
cln_dot_s                        37.9    0.0014    0.0018     36.5
cln_dot_x                        33.7    0.0025    0.0016     74.5
cln_pupdate                      37.9    0.0007    0.0015     17.9
cln_scale                       162.4    0.0029    0.0013     18.1
cln_ghost1                      570.0    0.0032    0.0013      5.0
cln_sfloor                        8.3    0.0001    0.0012     17.2
vet_vgd_shell_int               238.0    0.0239    0.0010    100.8
vet_vgd_ring                    244.0    0.0058    0.0010     17.3
SeamStateRecvRaw                  3.8    0.0003    0.0009     85.6
cls_restrict                    143.2    0.0085    0.0008     59.3
cln_fsjo                         16.8    0.0079    0.0007    469.3
cln_cslat_sh                     30.7    0.0017    0.0006     56.7
cln_cslat                        30.7    0.0068    0.0005    220.9
Kokkos::ViewFill-1D               5.7    0.0000    0.0005      0.8
cln_fs0                          24.9    0.0113    0.0005    472.8
cls_prolong                     143.2    0.0018    0.0005     12.6
cln_tiet                          5.7    0.0009    0.0004    165.8
vet_vgd_shell_edge              238.0    0.0080    0.0004     32.7
### kgap.py p8.r4
kernels 11156 cycles(star_hist_row) 2
span 0.543 s busy 0.312 idle 0.231 per cycle
label                           k/cyc    kern s     gap s   med us
cln_hd_unpack                   534.0    0.0053    0.1291      7.9
vet_vgdgb_unpack                  5.0    0.0003    0.0270     75.2
RecvBuff                         15.5    0.0004    0.0093     25.3
vet_vgdgb_kunpack               239.0    0.0008    0.0072      3.3
Kokkos::ViewCopy-4D              16.5    0.0008    0.0067     47.0
cln_pcr2                        432.0    0.0181    0.0039     25.2
cln_apply_st                     84.0    0.0087    0.0038    104.4
cln_fsjr                        210.0    0.0035    0.0035     15.7
cln_fwbr                          7.5    0.0000    0.0035      5.6
duale_pay                         2.0    0.0000    0.0029     24.2
cln_hd_pack                     534.5    0.0052    0.0025      7.7
cln_dot_s                        37.5    0.0014    0.0016     36.6
cln_dot_x                        34.5    0.0026    0.0016     74.6
cln_pupdate                      37.5    0.0007    0.0014     17.9
cln_scale                       162.0    0.0029    0.0013     18.1
vet_vgd_ring                    244.0    0.0058    0.0011     17.3
cln_ghost1                      527.0    0.0030    0.0011      4.9
vet_vgd_shell_int               238.0    0.0242    0.0010    102.0
SeamStateRecvRaw                  4.0    0.0003    0.0010     86.8
SendBuff                         15.5    0.0004    0.0009     25.0
HistSums_row                      1.0    0.0005    0.0009    467.9
cln_sfloor                        8.0    0.0001    0.0009     17.2
cls_restrict                    144.0    0.0085    0.0008     59.5
cln_cslat_sh                     29.5    0.0017    0.0005     56.7
cln_cslat                        29.5    0.0065    0.0005    220.9
cls_prolong                     144.0    0.0018    0.0005     12.6
vet_vgd_shell_edge              238.0    0.0078    0.0005     32.0
cln_fs0                          22.5    0.0102    0.0005    473.6
cln_fsjo                         15.0    0.0070    0.0005    468.6
Kokkos::ViewFill-1D               5.5    0.0000    0.0004      0.8
### kgap.py p4.r0
kernels 220444 cycles(star_hist_row) 40
span 0.747 s busy 0.604 idle 0.143 per cycle
label                           k/cyc    kern s     gap s   med us
Kokkos::ViewCopy-3D               0.6    0.0000    0.0474     41.6
cln_hd_unpack                   476.4    0.0058    0.0183      8.9
vet_vet_cln                       0.0    0.0000    0.0180    123.1
duale_pay                         2.0    0.0001    0.0075     37.8
Kokkos::ViewCopy-4D              16.9    0.0015    0.0067     88.7
cln_pcr2                        470.7    0.0368    0.0041     46.6
cln_fsjr                        288.0    0.0060    0.0038     18.4
RecvBuff                         17.0    0.0005    0.0025     26.7
cln_hd_pack                     476.4    0.0058    0.0018      8.9
cln_dot_s                        41.4    0.0029    0.0016     69.3
vet_vgd_unpack                    5.0    0.0005    0.0016    130.6
cln_apply_st                     92.5    0.0195    0.0016    210.9
cln_dot_x                        37.0    0.0053    0.0014    142.5
cln_pupdate                      41.4    0.0014    0.0013     33.1
cln_scale                       177.9    0.0061    0.0013     34.5
cls_restrict                    156.9    0.0174    0.0009    110.8
SendBuff                         17.0    0.0005    0.0008     26.6
cln_fwbr                          9.0    0.0001    0.0007      5.8
cln_ghost1                      468.4    0.0041    0.0007      7.1
cln_cslat_sh                     33.0    0.0027    0.0006     82.9
cln_sfloor                        9.0    0.0004    0.0006     42.1
vet_vgd_shell_edge              237.4    0.0069    0.0006     28.7
vet_vgd_shell_int               237.4    0.0480    0.0006    206.2
SeamStateRecvRaw                  4.0    0.0004    0.0006    112.8
cls_prolong                     156.9    0.0036    0.0005     23.4
cln_cslat                        33.0    0.0150    0.0005    455.5
Kokkos::ViewFill-1D               6.0    0.0000    0.0005      0.7
cln_cstie                        11.0    0.0018    0.0005    189.7
cln_fs0                          27.0    0.0241    0.0005    926.2
vet_face_out                      0.0    0.0000    0.0004     96.6
```

## Files (kept; none deleted)
- P4 reports, Caltech nsys01o_1201/P4:
  - p4.r0.nsys-rep 75 MB, p4.r1 71 MB, p4.r2 71 MB, p4.r3 75 MB;
  - p4.r0.sqlite 194 MB.
- New P8e sqlite exports in scale29ae_1129/P8e: p8.r1-r7.sqlite, 35-200 MB each, about 728 MB in total.
