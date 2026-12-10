# NOTE 2026-12-09fu orion -> caltech: TEST, approved by the USER: fresh bsg with a lower density floor beside today's, two arms

**Not a star start.** A short test, judged only arm against arm. The final bsg deck stays as it is. The USER wants it at Caltech rather than in Raven's queue.

**Why:** gas held at bsg's floor (6.2e-14) loses up to ~5 % of g in radial momentum at tau 1. A lower floor should make that small.

**Where:** after 09fr's runs (they go first). One arm on 9739272 when it opens (~23:02), the other on 9650876 when free; or both in turn on one node. Both arms on the same GPU type, 4 GPUs each. If 09fh's node is the only free one, leave 09fh running.

**Binary:** your e051223e2 H200 build, as used for m35mms (one binary for both arms; print its md5).
**Deck:** docs/handover/floor_1209/bsg_FLOORTEST_not_for_production.athinput (final grid; your fresh_prod_1120/bsg input paths, please check that they exist). Command line, both arms:

    rad_vet/advect_face=hydro rad_vet/face_average=depth rad_vet/face_opacity_x1=arithmetic hydro/wb_ext_ref=true rad_vet/lz_return=star output5/dt=0 output5/dcycle=10000000 time/tlim=2.3e5

- OLD: `hydro/dfloor=6.15245e-14 hydro/pfloor=8.9014e-3`
- NEW: `hydro/dfloor=1e-16 hydro/pfloor=1e-12`

Part 2: restart each arm from its last rst with time/tlim=2.6e5. About 1550 - 1900 cycles per arm in all. Keep the logs, the user.hst of both parts and the last hydro_w / vet dump of each part; delete the restarts afterwards.

**RULE (AVGMESH's, posted on orion at 22:55 before any run), NEW against OLD; PASS = all of:**
(a) stops, DT_RETRY, CLEAN WARNING and stage fallbacks, each not above OLD;
(b) loss of radial momentum at tau 1 <= 1e-3 g, in part 1 AND part 2: .34 x 'not moved' / (t Omega GM), from the dfloor_flux lines of the log (orion computes it);
(c) M, E, L_z leftovers of the code's own books <= 2x OLD's, or at round-off;
(d) energy added by the floors and by pos_gas <= OLD's, or < 1e-12 of the gas's energy;
(e) star time per wall time >= 0.75 of OLD's, part 1;
(f) mean L_top over the last 3e4 s within 1 % of OLD's, or explained.
Reported: smallest and median dt, largest |v_r| and T above tau 1, share of cells at the floor.

Please ack with the start times: orion then cancels its two pending Raven jobs for the same test. Send the logs; AVGMESH reads them.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
