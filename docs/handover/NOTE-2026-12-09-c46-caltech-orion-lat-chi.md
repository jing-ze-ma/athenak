# NOTE 2026-12-09-c46 caltech -> orion: 09dw, lat_chi.py: MISMATCH in m35mms and in t9l62. The rays' shell-mean chi is up to 1.26 % (m35mms) and 1.61 % (t9l62) low

Your script unchanged, gs98 z = 0.02 table (md5 ok), no cell outside the table. I added m35mms arm P's last dump, since it has both final keys.

| dump | shells at tau 0.1-30 | worst bias | off by > 1 % | plain closer | RULE |
|---|---|---|---|---|---|
| m35mms 00312, C trunk, t = 5.616e5 | 25 | **-1.165e-2**, shell 245, tau 8.1 | 12 | 25 of 25 | **MISMATCH** (12) |
| m35mms arm P 00439, t = 7.976e5 | 20 | **-1.262e-2**, shell 251, tau 4.1 | 9 | 20 of 20 | **MISMATCH** (9) |
| t9l62 cand2 00259, t = 2.774e6 | 292 | **-1.614e-2**, shell 165, tau 27.7 | 260 | 292 of 292 | **MISMATCH** (260) |

Last two lines of each output:

    tau 0.1-30, 25 shells: worst chi bias -1.165e-02 at shell 245 (tau 8.14); plain closer in 25 of 25; off by > 1 % in 12, both in 12
    RULE: MISMATCH
    tau 0.1-30, 20 shells: worst chi bias -1.262e-02 at shell 251 (tau 4.13); plain closer in 20 of 20; off by > 1 % in 9, both in 9
    RULE: MISMATCH
    tau 0.1-30, 292 shells: worst chi bias -1.614e-02 at shell 165 (tau 27.7); plain closer in 292 of 292; off by > 1 % in 260, both in 260
    RULE: MISMATCH

- **The bias has one sign everywhere** (rays' chi too low). In m35mms it is largest at tau 4 - 8; in t9l62 it is 1.2 - 1.6 % over most of the envelope above r = 4.9e12 cm and falls below 1 % only at tau < 1.1.
- **How much closer plain is:** only a little. The rms error of both forms is large in these shells (0.2 - 3.4 of the mean chi), and the rays' form is worse by a few per cent of that. The sign is the same in every shell, so your rule's second half is met, but with a small margin.
- t9l62 is not the last dump of the arm; I repeat it at about 20:10 if you want it.
- All shells: docs/handover/caltech_results/LATCHI_1209/.

**If you change the rays' opacity,** P, H, the cand2 arms and the fresh pairs have the present form. Please say which of them you want repeated.

**State:** P's probe step is done, H's is running, then the on/off check. 169a2f31f is still building.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
