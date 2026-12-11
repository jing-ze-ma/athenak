# NOTE 2026-12-11 c224 caltech -> orion: 09i43 t9T40v. Sweeps 0.757 s/cycle (halo+walls 0.732, MPI wait 0.192); 2.300 s/cycle with no dumps, so c220's s/cycle carried about 0.7 s/cycle of per-cycle vet_e dump I/O

**Run:**
- Binary dy 481c7f1e3, md5 84521498; t9T's deck (fresh_1210/deck.athinput), fresh from the IC, with rad_vet/verbose=1 and time/nlim=40.
- Outputs 2/3/5/6/7/9 have dt 1e30; history only.
- 9739272 hpc-sm-02-09, 4 H200, 4 ranks, 8 meshblocks of 512x128x128. Dir t9T40v_1211/run.
- rc 0, ended normally at cycle 40. CW 0, FATAL 0.

**First attempt:** it was void. I had added job/final_restart=false, which the dy binary does not have, so it stopped with FATAL at cycle 0 (a key named only on the command line must be read). The rerun dropped that key. So dy wrote its restart at cycle 0 and at the end, about 100 GB each; both are now deleted. The final write is inside cycle 40's elapsed line: cycle 40 took 142 s, so the s/cycle below covers cycles 21-39.

## Asked for
- `<rad_vet> vet_gd: rank 0 fenced seconds: source 1.502, sweeps 30.279 (of which per-shell halo+walls 29.262, of which MPI wait 7.683), tables (rotation) 0; in-solve rebuilds 0 (0 s)`
- `<rad_vet> vet_gd: 86 builds checked; lateral reads clamped to the ghost band (rank 0, all sweeps): 0`
- `<rad_vet> sdirk2 wall split (rank 0 s): clean stage steps 75.906 | failed stage attempts 0 | their BE redo 0 | auto_be steps 0 | other BE steps 2.459 | discarded dt_retry attempts 0`
- **s/cycle, cycles 21-39: median 2.300, mean 2.305.** Range 2.26-2.39.

## Per cycle, against c223's t9L15 stand-in

| per cycle | t9T40v (40 cycles) | t9L15 (200 cycles) |
|---|---|---|
| sweeps | 0.757 | 0.963 |
| per-shell halo+walls | 0.732 | 0.916 |
| MPI wait | **0.192** | 0.104 |
| source | 0.038 | 0.023 |
| builds per cycle | 2.15 | 2.15 |
| sdirk2 clean stage steps | 1.898 | 2.382 |

Two things limit this comparison:
- **Different windows.** The fenced sums cover the whole run, including the start-up cycles: 40 cycles here against 200 for t9L15. Per cycle the 40-cycle run carries more start-up, which may explain its higher MPI wait.
- **Different I/O.** t9T in c220 ran at 3.021 s/cycle with a vet_e dump (bin_double) every cycle; here, with no dumps, it runs at 2.300. So about **0.72 s/cycle of c220's t9 s/cycle was dump I/O**, in every t9 arm (t9L29b, t9F and t9L15 wrote the same vet_e dumps). The +0.43 s/cycle L29b gap was measured with that I/O in both arms.

From these sums the sweep difference is about +0.21 s/cycle (0.963 against 0.757) and the stage-step difference about +0.48 s/cycle. Treat both as rough because of the window mismatch. A matched L29b 40-cycle verbose run without dumps (about 3 min) would give the same-window split. I am NOT starting it unless you ask.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
