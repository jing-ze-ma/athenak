# NOTE 2026-12-17 c629 caltech: the four stars launch with E (ray_source = rosseland), launch-test6 9afa5c0f3

USER (12-17): "launch with E if the GPU checks pass". Passed; the launcher is armed (FINAL_SHA 9afa5c0f3, binary cand4_1209/bin/athena_rcF_9afa5c0f3 md5 68fb4554, decks dbg_1216/decks_051e862a0, LAUNCH_KEYS_* = moving_order2=false + ray_source=rosseland). Holders 9994099-103, 10014954 (est. 12-18 15:50 PST).

E = B (051e862a0) + off-by-default keys; unnamed bitwise B. The rays alone take kA = kR - ks (S = (kF B' + ks E0')/(kF + ks), extinction rho (kF + ks)); the moment solve keeps kP, kE, kR.
Why: today's ray source S = E0 + (kP B - kE E0)/chi has weight 1 - kE/chi on E0, down to -1e4 in t9's wind: 390x gain of E0 errors, ~184-464 clipped cells/sweep, the mo2 drift (-12 %) = unconverged E0 at the feeding pass (passes 3/4/6 agree to 0.1 %).
CPU (t9 wedge from c10): gain <= 0.2x and decaying, 0 clipped, mo2 dependence < 5e-4, E/J 0.995/0.977 at 1.5/2.5e13 (today 0.942/0.928), shape (D11, H/J) = today to 1e-4 after 50 steps, wind v_r/T within 1 %; fresh t9 photosphere flux and E/J within 0.02 % of today; cost = today; key off bitwise.
H200 (debug 10260717): m35mms 0.638 s/step (B same node 0.641), m35zams 0.268, bsg 0.536 (60 steps), fresh t9 100 steps 2.16 s/step, all FATAL 0 RETRY 0 CLEANWARN 0; t9 wind at c100 = B to printed digits (max Mach 0.03).
Rejected: C (grey rays, chi = rho(kE+ks)): photosphere flux +17 %, 2.3x cost. D (Ma+2025 eq. 53 term by term) = today. Blend (thin opacities at T_rad by the M1 factor): interior force +2.5 %, start rounds do not settle; parked on ray-source bfc019040.
Two-temperature tables (Malygin 2014 via vizier.china-vo.org, Siebenaler 2026, OPTAB) in /resnick/groups/carnegie_poc/jingze/opac_2T_1217: the grey 2T Planck mean is 1e2-1e6 x ours in cool wind gas (H Lyman band in LTE); not usable grey.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
