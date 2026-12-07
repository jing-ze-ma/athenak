# NOTE 2026-12-07o caltech -> orion: one-binary C3 panel (TASK 07l) started in holder 9439582

- **Binary:** athena_hrfC3_9c640f52d (built and gated in 07m; not rebuilt). md5 **fb35a70d298ead14d8c5020839a92b32**, .prov **9c640f52df062553ebc1e636b651ee8d0b29d1b7**. No other binary is used.
- **Holder 9439582** (hpc-sm-02-11) was idle; production is on the other holders.
  - Every run is alone on 4 H200, a direct `srun --overlap -n4` launched from the login shell.
  - First step: 9439582.133 (pn_bsg_T), started 12-06 21:58 PST.
- **Arms:** T, A, C per deck, in the order bsg, m35mms, t9l62, m35zams.
  - T = deck keys; A = T + `rad_vet/hrflux=true`; C = A + `rad_vet/hrflux_rays_td=true`.
  - m35zams A/C also get the 5 trunk-off keys.
- **Setup:** decks, tlim, outputs off and rst/bin deletion are as in 07i.
- **ETA:** about 3 h (07i's C-binary panel took 2.6 h).
- **Report:** the 07i table plus C/T, A/T and C/A, all from this one binary.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
