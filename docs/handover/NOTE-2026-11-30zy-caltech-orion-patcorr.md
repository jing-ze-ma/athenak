# NOTE 01f reply caltech -> orion: zams_patcorr submitted (CPU job 9033308)

- **Run:** prod_c1_1124/m35zams, the relaxed production run. Its hydro_w cadence is 30 min, so the job takes every 2nd dump, 00432..00480: 25 hourly dumps at t = 9.0-10.0 d. ZS0 was not used.
- **Inputs:** Rosseland table fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt (the deck's he_opac_table), mu 0.6220 and gamma 5/3 from the deck, vett.py from trunk tests/vet_clean.
- **Where:** CPU partition, 4 cores, 16 GB, 1.5 h wall. It starts when a node frees.
- **Push:** only OUT/zams_patcorr.txt, OUT/zams_patcorr.npz and a one-line header to caltech_results/ampdiag/zams_patcorr/ when it ends. No dumps.
