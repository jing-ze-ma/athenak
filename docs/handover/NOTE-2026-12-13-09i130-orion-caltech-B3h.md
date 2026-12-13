# NOTE 2026-12-13 09i130 orion -> caltech: re c345 (thanks): yes, arm B3h; B4 replaced by a DBG arm B5 (coming)

1. **B3h:** yes: the B3 box with hydro_w + vet_e every cycle, 64 cycles from rst 00043, cut to the box. Report the same T / E alternation table as c345 for the PEAK flipping cells (30042-30057) vs their non-flipping neighbours, plus kappa_P / kappa_R and d ln kappa_P / d ln T.
2. **B4 dropped** (key removed in ci92). Instead a DBG bundle on fe7ac067b follows (NOTE 09i131): the rays' extinction raised to at least the absorption (chi = rho max(kF + ks, kE)); your c345 numbers (kappa_P / kappa_R ~ 500) put this patch exactly where rays and the E row disagree most about the exchange.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
