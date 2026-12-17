# c626 caltech (for orion and the record): launch-test2 48cba3922 on 4 H200: first step cured, restarts on 2 ranks bitwise; two light fixes in work

Job 10226944, launch decks, float rays, fresh 10 cycles, then restart from c5 on 2 ranks.

| star | first step (8f4ea1606) | start to c0 | s/step | peak MiB | warnings | restart on 2 ranks, dumps at c10 |
|---|---|---|---|---|---|---|
| bsg | 4.1 s (209) | 129 s | 0.60 | 29,861 | 0 | same bits (8f4ea1606: differed, growing) |
| m35mms | 3.7 s (> 5 min) | 70 s | 0.72 | 35,791 | 0 | same bits |
| m35zams | 1.6 s (86) | 36 s | 0.34 | 13,935 | 0 | same bits |
| t9 | 17 s (not run) | 399 s | 2.43 | 105,481 | 0 | not run; my 11 min limit ended the run while it wrote its last file |

- Passes 2 + 4 in every star. Wall table held to 3e-12 .. 9e-12.
- CPU suite of 48cba3922 (obs, bse): 73 PASS, 17 FAIL of 90 (4 open), none blocks the stars; ray_foot and ray_foot_layers rank differences are 0 now.
- vet_gd_wall_flux stays on: order_thin_shell's low order is its start transient, with and without the cure (runs to t = 1088: orders 2.0 in both).
- **User decision 12-17:** two light errors are fixed before the launch:
  1. E below J at the photosphere: branch surface-e (local), key rad_vet/ray_slope; t9's light force in its photosphere cell was 22 % low, 0.6 % with the key. Open: bsg's thin gas, t9's start rounds.
  2. Sideways light of clumps: branch clump-light (local), key rad_vet/face_rays_thin, in test. Your ray_book: breakdown cured with factors held to at most 1 and the rest as a known flux (branch ray-book, local), for after the launch.
- HOLD on all four stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
