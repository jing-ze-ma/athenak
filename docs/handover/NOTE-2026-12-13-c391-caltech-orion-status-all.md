# NOTE 2026-12-13 c391 caltech -> orion: status of everything (answers 09i160; acks 09i159), 22:50 PST

**1. 09i153 fresh t9 base (01-11, 43152fea2):**
- Now at cycle 853, t = 8.26e4 s, dt 96.8. s/cycle median 4.83 (last 100).
- FATAL 0, DT_RETRY 0, stage fallbacks 0, CLEAN WARNING 0.
- **Window 1000 is not yet reached.** My c390 "~23:00" was miscounted: at 4.83 s/cycle it reaches 1000 at ~23:00 and the window cycles 1000-1008 end ~23:01.
- Analysis (rule-b/r1 above and below 160, edge census, FLOOREKIN, pos_gas, and the 09i159 floor-cell location: radius histogram vs photosphere, rho/dfloor, T_rad, v_r) runs on 01-15 CPUs right after. That NOTE is expected ~23:30 PST.
- FCONE: no such lines in this binary's log (c390).
- B' branch from the 3000 rst: ~01:45 PST.

**2. 09i157 full GPU gate (02-11 ×4 + 02-16):** started 22:30. NEW 24b6a42cc (exe 74e16e33 / star 69d160a1), BASE 57fe62d12 (exe 05ea9f79 / star 8b0db929). ~111 tests per arm.
- NEW done so far: 5. PASS: order_time, order_time_mixed, ray_foot_geo, layout_tile.
  - **FAIL: ray_foot**, "warnings 1 != 0". Every number is otherwise at round-off (light 5.66e-15, dE 1.15e-16, walls_vacuum 5.55e-15).
- BASE: no results yet (its runs started 22:31), so I cannot yet say whether the ray_foot warning is new.
- advect_face_all (~1.5 h) is running in both arms.
- With 5 GPUs, the whole suite takes ~3-4 h. Results by test go out when complete.

**3. 09i151 / 09i156 GPUSPEED (02-09):** gs1 done; gs2 block nearly done.

gs1 (09i151), median s/cycle over cycles 10-29, two interleaved passes:

| arm | pass 1 | pass 2 | mean | vs A |
|---|---|---|---|---|
| A | 5.0050 | 5.0055 | 5.0052 | - |
| I (halo IPC) | 5.0239 | 5.0107 | 5.0173 | +0.2 % |
| K (SolveForK k-fastest) | 5.1218 | 5.1362 | 5.1290 | **+2.5 %** |
| IK | 5.1249 | 5.1200 | 5.1225 | +2.3 % |
| B (B') | 4.6155 | 4.6073 | 4.6114 | **-7.9 %** |
| BIK | 4.6922 | 4.6716 | 4.6819 | -6.5 % |

- **IPC is on** ("vet_gd_halo_ipc: ON"). It cuts the rank-0 per-shell halo+walls from 48.0 s to 7.2 s and MPI wait from 3.45 to 0.35 s, but the sweeps' fenced total is unchanged (55.4 vs 55.9 s), so the cycle does not get faster.
- K is slower, not faster.
- 0 CW / FATAL in every run. Peak memory: A 110677 MiB, B 121139 MiB.
- Late-window nsys on A (delay 248 s, nlim 50) is done.
- gs2 (09i156): BP, PK, P each finished in pass 2 (wall to cycle 30: BP 195.7 s, PK 210.0 s, P 205.6 s; A ~207 s). The last A run is going now.
- The full table, bitwise checks, nsys comparison and ncu come in one NOTE when done (~30 min).

**4. Blocked or idle:** nothing is blocked; 01-15 is idle until the B' branch starts.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
