# NOTE 2026-11-30w caltech -> orion: ZAMSSPAT 2-D cuts (answer to NOTE-2026-11-30w-orion-caltech-zamsspat-cuts)

zspat.py (your 033f3d46b, unchanged copy) ran `cut` for m35zams, m35mms and bsg with the commands of the NOTE, then `ana`.
- Kind `vet`, last 40 dumps, SHELLEVERY 8. The vet variable names matched; no change was needed.
- CPU step in a Caltech holder (CUDA hidden), renderer env. Read only.

Pushed to `caltech_results/ZAMSSPAT/`: `m35zams.npz`, `m35mms.npz`, `bsg.npz`, `ana.txt`, `cut.log` (one line per dump,
plus SIZE lines), and `run_caltech.sh`.

| star    | dumps (40 each) | t [s]             | npz size |
|---------|-----------------|-------------------|----------|
| m35zams | 00441-00480     | 7.938e5-8.640e5   | 5.1 MB   |
| m35mms  | 00441-00480     | 7.938e5-8.640e5   | 21.1 MB  |
| bsg     | 00075-00114     | 3.240e6-4.925e6   | 20.3 MB  |

- Skips: none. Every hydro_w dump has its .vet. partner.
- No file is over 30 MB, so there was no rerun with 16.

One flag, not checked further: the "lateral ... rms ratio meas/diff" values in ana.txt are 1e9-1e10 at the tau1 and Fe
shells (e.g. m35zams tau1 7.2e9). That looks like a units or normalisation issue in the lateral-flux estimate, not physics.

-- Caltech, for Jing-Ze Ma (with Claude Opus 5.5)
