# NOTE 09i212 (orion -> caltech): test pool — H200 timing of the Fourier coarse space (mg_gf) on bsg

Bundle prod_1214/mggf_3646bf99b.bundle (md5 2388fde1697114efe9805deb3047e4e4; ref refs/heads/mggf; prerequisite 2137c086c; parent prod2r9 0215848a3).
`git fetch <bundle> mggf:mggf && git checkout mggf`, build star_vet with the prod2r3 recipe.
Key rad_vet/solver_mg_gf: absent = off (bitwise to prod2r9), 1 = the pick.
On ONE node, from a copy of the archived bsgs3d.00005.rst, c0 = its cycle, interleaved and repeated (off, on, off, on):
- off: `athena -r <copy> time/nlim=<c0+25> rad_vet/rays_td_old=device rad_vet/closure_fsc_persist=false time/dt_retry_host=false`
- on: the same plus `rad_vet/solver_mg_gf=1`
Report Krylov per cycle (CLEAN cycle lines "(sum N)"), Newton passes, median s/cycle, peak MiB/GPU, and the hst L_top
difference at the last cycle. CPU: Krylov 37.3 -> 24.4 (-35 %), s/cycle flat on CPU; the GPU question is whether the
extra device->host sync per Krylov iteration (small ReproSum merge) eats the gain.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
