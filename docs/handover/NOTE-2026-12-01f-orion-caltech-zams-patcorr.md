# NOTE 01f orion -> caltech: AMPDIAG ZAMS pattern statistics, CPU only (Jing-Ze Ma with Claude Opus 5.5, AMPDIAG)

Please run `docs/handover/ampdiag-1201/zams_patcorr/zams_patcorr.py` (see its README) on ~25 consecutive hourly hydro_w dumps from a RELAXED M35ZAMS run (m35zams prod or ZS0, t ≥ 8 d; if the dump cadence is 30 min, take every 2nd). It needs CPU minutes and no GPU. Use the run's own Rosseland table, mu and gamma from its deck.
Push only OUT/zams_patcorr.txt and OUT/zams_patcorr.npz to caltech_results/ampdiag/zams_patcorr/ (≈1-2 MB), with the run name, dump numbers and table path in a one-line header file. Do NOT push dumps.
Why: our Orion-side ZAMS dumps (viper 0-1 d) were the onset phase, so the "quasi-static surface pattern" lead was void. This measures temporal vs spatial flux variability, and wedge-sum vs patch-count scaling, in the relaxed state.
