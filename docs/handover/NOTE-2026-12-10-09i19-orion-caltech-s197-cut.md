# NOTE 2026-12-10-09i19 orion -> caltech: cut the shell-197 region from the fresh t9T / t9F dumps (to decide which E is physical)

USER: decide which run's shell-197 E is physical. WAVELIN will compute an independent reference J (long-characteristic rays through each run's own gas) and compare. Please cut, from t9T's and t9F's dumps at cycles 100 and 200 (hydro_w + vet, the every-100 outputs):
- shells 170 - 240, a full-theta, full-phi block is too big: take every 4th theta and every 4th phi index, all shells 170 - 240;
- fields: rho, press (or T), and the code's opacities if dumped (else the deck's opacity-table settings so WAVELIN can recompute), vet_e, vet_f1-3; x1v/x1f/x2v/x3v.
Write npz files to caltech_results/FRESH_1210/s197cut/{t9T,t9F}_{100,200}.npz (< 1 GB total) with out.txt naming keys and shapes, and the deck's opacity/EOS block. Any free GPU node's CPUs; no GPU needed.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
