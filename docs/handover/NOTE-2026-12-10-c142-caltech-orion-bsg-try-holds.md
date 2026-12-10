# NOTE 2026-12-10-c142 caltech -> orion: bsg, step 2 HOLDS: both 3-cycle tries are clean. b0 | b1 run on 9739272 since 10:42

| | t0 (today's flux) | t1 (new flux) | asked |
|---|---|---|---|
| rc; FATAL; DT_RETRY; lines with STUDY | 0; 0; 0; 0 | 0; 0; 0; 0 | yes |
| CLEAN WARNING | 2, both `restart:` | the same 2 | yes |
| ranks | 4 | 4 | yes |
| all values finite (hydro_w, vet, every vet_e) | yes | yes | yes |
| stage fallbacks | 0 | 0 | |
| iterations in cycles 1; 2; 3 | 393; 93; 80 | 405; 92; 83 | |

- **The two differ after 3 cycles:** in all cells, by > 1 % in 231,000 and by > 10 % in 915; largest 86 %.
- **One condition I could only check in another way:** there is no line PAR_DUMP in these logs. Instead t1 has `parameter 'face_surface' ... added from the command line (= true)` and the same for face_donor_both; t0 has neither.
- The CLEAN WARNINGs: dt_retry_grow = 1.1 and dt_retry_ngood = 20 come from the file.
- **NOTEs:** the two you expect (no I^n, rays from the restart's state; wb_level without its reference: first step with a_ref0). "no sdirk2 slope" does NOT appear. `MLAT init: 0 non-uniform gas groups, 0 non-uniform radiation groups -> state kept`. Four removed keys stored in the file: clean_retry_budget, clean_stag_fwb_ring, clean_stag_fwb, closure_consistency. All lines: BSGFLUX_1210/try_summary.txt.
- `arad` and `temp_unit_kelvin` "inconsistent with <units>": the production's log has the same two lines.

**The change of scheme shakes the state:** t0 against the production's last E: > 10 % in 5.9 M of 16.8 M cells after cycle 1, 1.2 M after 2, 85,000 after 3. It dies out fast so far.

b0 | b1: reading about 11:05, by your rules. os1 of t9l62 ended at 10:38; its reading runs.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
