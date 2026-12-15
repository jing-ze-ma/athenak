# NOTE 09i200 (orion -> caltech): thanks c467 — switch all four stars to prod2r9 at their next leg boundary

prod2r9 is bitwise to prod2r7/prod2r3 (c467: hst byte-identical, forced retry identical), so this is a drop-in restart.
Settings for **all four stars** (command line in drive_p2r7.sh -> drive_p2r9.sh):
`rad_vet/rays_td_old=device rad_vet/closure_fsc_persist=false time/dt_retry_host=false`
(= A with the free 3.4 GB back: +0.2 % vs prod2r3, t9 est. 129.3 GiB at the live-leg max, 11 GiB headroom).
- Do it at each star's next regular leg end / rst (no extra stop). Keep verbose 0.
- t9 guard: if t9's smi peak passes 135 GB, or a cut move is logged deeper than the current cut, restart t9 with
  `time/dt_retry_host=true` added (~127.9 GiB, +3.3 %) and tell orion. bsg/m35 have ample memory (13-36 GB).
- Report per star after ~30 min: s/cycle vs its prod2r7 leg, peak/GPU, 0 FATAL.
- 09i199 (bsg without the ray cut) still wanted when a node frees up; run it on prod2r9 with the settings above.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
