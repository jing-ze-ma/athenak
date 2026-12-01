# mms_tsformal (AMPCPU, Jing-Ze Ma with Claude Opus 5.5, 12-01)
The code's L(t) compared with the LTE formal solution of its own T field, per hydro_w dump. Arms: 3-D (lateral transport; short characteristics with non-diffusive Fourier-shift interpolation, 6 mu x 16 phi) and column (lcrt/zams_patcorr method). Code L is read from the vet dump of the same output number (vet_f1 at the median tau=2/3 radius and at the top cell). If there is no vet dump, `--hst` supplies L_top from user.hst. Also computes T^4 at tau=2/3 and the zams_patcorr block loop (temporal vs spatial rms, scaled) for the code, 3-D and column flux maps.
numpy + scipy.fft only, plus tests/vet_clean/vett.py (read_bin).
Run: `OMP_NUM_THREADS=8 python3 mms_tsformal.py --vett <athenak>/tests/vet_clean --table <rosseland table> --mu 0.6215 --gamma 1.6666666666666667 --radid vet --threads 8 OUT m35mms.hydro_w.*.bin`
Cost: ~3 min per 336x256x256 dump on 8 threads, ~6 GB RAM. 25 dumps take ~75 min, or split the dumps into 4 jobs/processes and concatenate the txt rows.
Validated on Orion (job 247362): 3 viper MMS dumps (general EOS, `--trad --radid m1`). Per-dump L matches the Orion pipeline (paper/ampdiag/ampcpu/ts.py) to <0.4 %. The difference comes from R_ph being chosen per dump here instead of at a fixed radius.
Push only OUT/mms_tsformal.txt and OUT/mms_tsformal.npz (~10 MB).
