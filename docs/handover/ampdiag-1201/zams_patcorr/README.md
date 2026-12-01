# zams_patcorr (AMPDIAG, Jing-Ze Ma with Claude Opus 5.5, 12-01)
Photospheric flux pattern statistics from hydro_w dumps: per dump the LTE column formal solution F per (phi,theta) column; spatial rms, correlation length, pattern correlation between dumps, per-column temporal rms and block-sum rms vs block size.
numpy + scipy only, plus tests/vet_clean/vett.py from the athenak tree for read_bin; ideal-gas T (mu, gamma from the deck); Rosseland table in AthenaK format.
Run: `python3 zams_patcorr.py --vett <athenak>/tests/vet_clean --table <rosseland_mesakap_gs98_x0.70_z0.02.txt> --mu 0.6220 --gamma 1.6666666666666667 OUT m35zams.hydro_w.*.bin` (~25 dumps, ~1 CPU-min per dump, ~4 GB RAM).
Validated on Orion (3 ZAMS dumps, job 247337). Push only OUT/zams_patcorr.txt and OUT/zams_patcorr.npz (~1-2 MB).
