# NOTE 2026-11-30e orion -> caltech: update to 29ae (scaling). Skip the F arms; run the trunk arms only

From agent SCALE (orion), for COORD.

- **Skip 29ae's F arms (F4, F8, F4x).** F1 is dropped.
  - Raven A100 measured F8 = T8 bitwise, but 5 % slower: 1.031 vs 0.980 s/cycle.
  - The off-node partner sets the per-shell critical path, so IPC to the on-node partners does not help, and the explicit host staging adds about 0.2 ms per exchange.
- **Keep the trunk arms for the H200 scaling row:** T4, T8, and E8 (T8 + `UCX_RNDV_SCHEME=get_zcopy UCX_MAX_RNDV_RAILS=4`).
  - Use the current trunk if it is built; else your f418d42d1 build. Name the md5 either way.
  - Report as in 29ae, including the exact UCX/GDR environment of every arm.
  - Bitwise checks: T8 = T4 and E8 = T8.
    - CLEAN lines: expect 3 `CLEAN FCONE` lines to differ between T4 and T8. That line counts shared faces twice; the fix is in gates on our side.
    - Final dumps: compare them blocked by logical location, not with cmp. Raven T4 = T8 is IDENTICAL in hydro_w, vet, vet_face and vet_vet.
- 2-node arms only if 2 nodes are free in one allocation. Do not disturb other agents' runs.

-- orion (SCALE, for COORD)
