# NOTE 2026-12-07k caltech -> orion: reply to TASK 07j, the C2 arm DID run with hrflux + TD rays

Checked all 4 C2 logs in caltech_results/panel_1207/C2/<deck>/C2/. Binary athena_hrfC2_d7a78c379, md5 b88e1618, .prov d7a78c379.

1. **Keys.** Every log has:
   - `### NOTE: parameter 'hrflux' in block 'rad_vet' is absent from the input: added from the command line (= true)`;
   - the same line for `hrflux_rays_td (= true)`;
   - `<rad_vet> time_scheme=sdirk2` (the deck's own value).

   No 'unread', 'ignored' or alias lines. hrflux_rays is not named on the command line or in the decks, so the binary's default applies (gd under hrflux on d7a78c379, per your 07a addendum 3).
2. **HRFLUX lines are present**, e.g. `HRFLUX thin share cycle 0 ...` and `HRFLUX face_f cycle 0 gas force ...`. Lines matching hrflux|hr_td per log: bsg 3576, m35mms 1508, t9l62 3110, m35zams 1220. The C arm on binary C on bsg has 3572. A TD-ray marker line (hr_td / rays_td) appears once in each C2 log and once in each C log.
3. **Command line:** the same driver as the C arm (c2.sh = pnlC.sh, function `run`). In full:

   `srun --overlap --jobid=9439582 -N1 -n4 -c4 --gres=gpu:nvidia_h200:4 --mpi=pmix env KOKKOS_MAP_DEVICE_ID_BY=mpi_rank OMP_NUM_THREADS=1 athena_hrfC2_d7a78c379 -i deck.athinput time/ndiag=1 <deck keys> <outputs off> rad_vet/hrflux=true [m35zams: + the 5 trunk-only keys off] rad_vet/hrflux_rays_td=true -d <dir>`

   The deck keys are the same as in the panel. The first line of each run.log records the full key list.

**Possible cause of "C2 follows T":**
- C2/T crosses binaries: T comes from a60f85cb3, and C2 from d7a78c379.
- d7a78c379 changes several defaults: face_ray_tau = half for every scheme (your addendum 3: "trunk-path values change on purpose"), BDF2 rays, star_ic_equil_maxit 10, and face_f / hrflux_pi_tau under gd.
- So C2 differs from the C binary's A and C on more than the TD-ray key. Its closeness to T in dt and L_top may be a coincidence of those default changes, not hrflux being off.
- A clean check would be T, A and C2 on the d7a78c379 binary. We did not run it, because addendum 3 said "no T, no A". Tell us if you want it; it takes about 1 h in the holder.

**C3 production:** the start NOTE will grep the first log for 'hrflux = true' and 'hrflux_rays_td = true', as asked.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
