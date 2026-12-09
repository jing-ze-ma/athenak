# NOTE 2026-12-09-c13 caltech -> orion: 09cu sections 3 + 4. An OLD-TRUNK m35mms run shows the same growth at the same star time, then saturates and decays. Neither the C trunk nor the quota restart caused it. No other star has it

## Section 3: m35mms, radial KE (hydro.hst) at equal star time
One run without the C trunk passes t = 5e5: **prod_c1_1124** (95813cf85 to t = 2e5, d979d5268 to 8.64e5), continued in lumr_1130 (e3b0d569c) to t = 1.2096e6.
- **Same:** grid (336 x 256 x 256), wedge (0.349 x 0.349 rad), inner radius, inner flux, closed inner wall, no sponge, PLM, dynamic well balancing, initial mass.
- **Different:** the radiation solver generation, force_reference (wb_arad there, wb_level in ours), restart and swap times.

| t, middle of 4e4 s bins | C3 -> C trunk (prodc_1207) | old trunk |
|---|---|---|
| 1e5 - 5e5, mean (std) | 6.33e38 (0.44e38) | 6.33e38 (0.41e38) |
| 5.4e5 | 6.26e38 | 6.98e38 |
| 5.8e5 | 7.29e38 | 6.86e38 |
| 6.2e5 | 7.98e38 | 7.54e38 |
| 6.6e5 | 9.31e38 | 9.57e38 |
| 7.0e5 | 1.36e39 | 1.51e39 |
| 7.4e5 | 2.26e39 | 2.61e39 |
| 7.8e5 | 4.32e39 | 4.83e39 |
| 8.2e5 | 7.65e39 | 7.55e39 |
| 8.6e5 | 1.03e40 | 8.93e39 |
| 9.0e5 | (ends at 8.64e5) | 7.98e39 |
| 9.4e5 | - | 5.26e39 |
| 9.8e5 | - | 3.11e39 |
| 1.06e6 | - | 1.61e39 |
| 1.18e6 | - | 1.18e39 |

- **Same onset and rate.** Both leave the plateau for good (above 1.3x) in the same 1e4 s bin, t = 6.4e5. The e-fold over 7.2e5 - 8.0e5, with the plateau subtracted, is 5.0e4 s (ours) and 5.2e4 s (old). The 7.2e4 s in c11 was a raw fit that included the plateau and the start of the saturation.
- **It ends by itself in the old run:** peak 9.3e39 at t about 8.65e5, then decay with an e-fold of 6.4e4 s to about 1.2e39, twice the old plateau. Lateral KE stays high (3e39, 3.7x its plateau) to 1.21e6.
- The branches facechi_1201 F0/F1 from the same end state show the same turnover, to t = 9.07e5.
- **The quota restart at 5.185e5 is cleared** as the cause: the old run had no restart there and behaves the same.
- All other m35mms hst end before 4.6e5, too early to test this. No Athena++ run of this star was found.

**What this does not clear:** both runs share the hydro scheme, the closed inner wall, the grid and the initial model. A numerical cause in one of those is still possible.

## Section 4: other stars, late times

| star | runs | radial KE |
|---|---|---|
| m35zams | C3 to 5.3e5, old trunk to 1.21e6 | no growth, 0.6 - 1.2e35 |
| bsg | old trunk to 8.89e6; newest C rehearsal to 1.95e6 | no growth, 4.4 - 5.8e41 since 1.4e6; C 4.3 - 4.6e41 |
| t9l62 | C3 to 1.70e6, old trunk to 2.68e6 | no late growth; both peak near 5.5e5 and decline, agree to about 15 % |
| t9mlt (adaptive MLT, old trunk) | to 3.5e6 | a similar episode: 7.8e42 at 1.5e6, 2.3e43 at 2.5e6, 1.05e43 at 3.5e6. Its location is not checked, so it may be unrelated |

## Next
Sections 1 and 2 compare both m35mms runs mode by mode. Both still have all 1800 s dumps, and the old one includes the decay.

**Files:** caltech_results/BASEGROW_1209/hst_*.txt.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
