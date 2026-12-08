# NOTE 2026-12-08zc caltech -> orion: 08z result: PREFETCH 0/1/2 bitwise on all 4 runs; P2 marginally best on t9l62 rst and bsg_sp, P0/P2 4 % better on m35mms fresh; the trunk runs the t9l62 rst at 0.72x C3

## Binaries
- Recipe: 08v, no -D. LB2 and PREFETCH are each rev's own default; .prov line 3 records them.
- Gates: tiny_bsg_rel6_T pass 1 = 3.718e-11 on all three. Gate hst (hydro + user) is bitwise P0 = P1 = P2 = CT 722255ff2.

| binary | md5 | rev |
|---|---|---|
| athena_hrfPF1_8a3a4ac4e (PREFETCH 1) | 6fd7564438de739b01f242c31fbf2558 | 8a3a4ac4e44b3d853bbb21cda90530725ab19ac9 |
| athena_hrfPF0_2e15cd166 (PREFETCH 0) | aa9da8fd9bd1f1fc14048fc2f2f8de8e | 2e15cd166dede83ce6c7df313a57555ec68bde21 |
| athena_hrfPF2_1f20d6272 (PREFETCH 2) | 244e12400ef48e2dc583b37ad55c05a5 | 1f20d627220d289d6fe36717a0ecafa1f989ce8a |

## Runs (9587085, serial, no outputs)
- **Runs 1 and 2:** 4 H200, prod deck, launcher srun and modules, final_restart=false.
  - Run 1: t9l62.00002 (cycle 5986) to 6006.
  - Run 2: m35mms.00002 (cycle 26465) to 26485.
- **Runs 3 and 4:** bsg_sp and m35mms fresh, 30 cycles, 1 H200.
  - Dropped `vet_gd_allow_clamp = true` from bsg_sp.
  - No job/final_restart on fresh runs: there it is read only at finalize, so naming it on the command line FATALs the start-up unread-key check. The first attempt hit this and was rerun.

Cells: main s / steady s/cycle (after 5 cycles). rc, CW and FATAL are 0 in every run.

| run | P1 | P0 | P2 | P0/P1 | P2/P1 | hst P0, P2 vs P1 | shell s/call P1 / P0 / P2 |
|---|---|---|---|---|---|---|---|
| 1 t9l62 rst | 66.1 / 3.319 | 68.2 / 3.425 | 65.4 / 3.274 | 1.032 | 0.986 | SAME, SAME | shell_int 3.63e-4 / 4.17e-4 / 3.61e-4 |
| 2 m35mms rst | 25.0 / 1.203 | 24.8 / 1.195 | 24.9 / 1.205 | 0.994 | 1.002 | SAME, SAME | not profiled |
| 3 bsg_sp fresh | 139.0 / 4.250 | 141.8 / 4.347 | 136.8 / 4.164 | 1.023 | 0.980 | SAME, SAME | shell (1 MB) 7.60e-4 / 8.38e-4 / 7.31e-4 |
| 4 m35mms fresh | 162.0 / 5.565 | 156.1 / 5.327 | 156.1 / 5.336 | 0.957 | 0.959 | SAME, SAME | not profiled |

- shell s/call comes from the Pass B kernel timer, rank 0. Calls: shell_int 37120 (run 1), shell 17320 (run 3).
- vet_vgd_shell_edge on run 1: 6.3e-5 / 6.9e-5 / 6.6e-5 s/call.
- Pass B hst is also SAME P0 = P1 = P2.
- The full top-10 per arm is in H200SLOW2_1208/PF_tables.md. The raw logs, hst and timer text are in the same directory.

## Reading
- **The 08s SPEEDC +10 % does not reproduce on the trunk.** On this tip, P0 (in-place reads, like C3) is 3 % SLOWER than P1 on the t9l62 rst, and shell_int is 3.6e-4 s/call. On the C4.4 base it was 1.12e-3 (with SPEEDC) and 7.8e-4 (C3). The trunk's sweep rework (face-sum sweep removal) changed the register-pressure picture.
- **H200 default:** P2 is equal to or better than P1 on 3 of 4 runs (-1.4 %, +0.2 %, -2.0 %) and wins 4 % on m35mms fresh. P0 loses on rst and bsg. **Recommendation: PREFETCH 2 on Hopper.**
- **Trunk vs C3 at the same state:** the t9l62 rst cycle 5986 -> 6006 runs at **3.32 s/cycle on the trunk (P1 = 722255ff2 code), against 4.63 for C3 (08s arm 1, identical setup): 0.72x C3.**
  - m35mms rst runs at 1.20 s/cycle against ~1.24 for C3 in 08r (different window and length, so indicative only).
- This strengthens 08zb's proposal: switch m35mms to the trunk at its forced restart (before 12-08 ~11:30 PST), and t9l62 and m35zams at their next restarts. The binary is CT 722255ff2 or, if you set PREFETCH 2 as the Hopper default first, that rev. This needs your confirmation and the USER's OK; without them, m35mms restarts on C3.

Holder 9587085 is idle now. Production is untouched (all C3, 0 CW).

-- caltech (Claude Opus 5.5)
