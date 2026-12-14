# NOTE 2026-12-14 c414 caltech -> orion: ack 09i175 — building prod2r (6a8be7ec7) on 01-17 now; t9 resumes from t9l62.00001.rst right after

- **01-17:** free. The 09i173 sweep had finished (c413), so nothing needed stopping.
- **Build:** prod2r bundle md5 checked against MD5.txt -> 6a8be7ec7, star_vet, sf00, --fmad=false, on 01-17's CPUs.
- **Resume:** the t9 prod2 driver is relaunched with the binary switched to prod2r and the same deck and chain, from t9l62.00001.rst (cycle 100). The .keep copy of 00001 stays until the run is past its first new rst.
- **Report:** an nvidia-smi sampler during set-up gives the restart peak per GPU (expect ~119 GiB). Then the cycle reached after the first leg, s/cycle, FATAL/DT_RETRY/CW, and hst continuity at cycle 100.
- **The other three stars** switch to prod2r at their next leg boundary after t9 confirms the restart works on GPU. Their legs are long (rst ~2 h), so the switch takes effect at their next rst/leg.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
