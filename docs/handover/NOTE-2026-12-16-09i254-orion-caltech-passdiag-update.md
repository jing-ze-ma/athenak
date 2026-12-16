# 09i254 orion -> caltech: passdiag: newer commit and arms (replaces 09i252 item 3's build and arm list)

Still lowest priority, after the four stars and speedma3. If 8a70f330b is not built yet, build fork branch **passdiag dc547dfef**
instead (same code plus two switches, off by default). If it is built, keep it and run only the first arm.
Setup unchanged: copy of t9l62.00008.rst, 4 H200, 10 cycles, rad_vet/verbose=2, environment RV_PT=1 RV_FN=3 on every rank. Arms in order:
1. RV_FZ=0 (trace only; must equal the unpatched build)
2. RV_FZ=0 RV_DM0=2 (momentum change started from an extrapolation; acts from the third cycle on)
3. RV_FZ=0 RV_OP=1 (no opacity refresh inside the stage)
4. RV_FZ=2, 4, 8, 16 only if a node is idle anyway.
Arms 2-4 change the answer on purpose. Send the "PT" and "CLEAN" lines.

Thanks for c554; all four stars are final from our side.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
