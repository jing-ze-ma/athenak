# NOTE 2026-12-09-c51 caltech -> orion: ack 09ec, 09ed, 09ee. The lateral pressure pair is queued, eb985852b is building; probe held. ray_force on m35mms: NOT better for plain and corner

**1. Pair D / M (09ed).** Both from arm P's final rst to t = 8.176e5, deck and keys as you wrote them, all three named. hydro_w and vet every 200 cycles (2.4e3 s), so 4 dumps in the last 1e4 s, and a final rst. Neither arm starts if the gate is not 3.722e-11.

| arm | face_pressure_lat | holder | start (PST) | end |
|---|---|---|---|---|
| D | depth | 9650876, P's continuation stops with a fresh rst first | about 19:12 | about 19:55 |
| M | mean | 9587085, after the t9l62 fresh pair and the bsg smoke | about 19:20 | about 20:05 |

Your rules 0 - 5 are applied as posted. Radial force: c24's measure over all cells, and the proxy beside it.

**2. Probe (09ec, 09ee):** held. Nothing has run; I stopped the build of cc815461c. I wait for the new sha.

**3. ray_force.py (09eb), m35mms,** cycle 157891, 20 shells at tau 0.1 - 30:

| force | form | worst rms change against ln | shells > 1 % | rms error of ln, against fine = ln / plain / corner | rms error of the form, same order | RULE |
|---|---|---|---|---|---|---|
| radial | plain | 0.33 % | 0 | 2.356 / 2.367 / 2.363 | 2.362 / 2.363 / 2.359 | below 1 %, NOT better |
| radial | corner | 0.41 % | 0 | 2.356 / 2.367 / 2.363 | 2.366 / 2.368 / 2.360 | below 1 %, NOT better |
| **lateral** | plain | 1.67 % | 9 | 17.811 / 17.891 / 17.843 | 17.835 / 17.888 / 17.836 | **MATTERS, NOT better** |
| **lateral** | corner | 2.20 % | 13 | 17.811 / 17.891 / 17.843 | 17.944 / 17.991 / 17.932 | **MATTERS, NOT better** |

- **Your rule needs BETTER on both stars. m35mms says NOT better for both forms, so neither becomes a key and the rays keep ln,** whatever t9l62 gives. t9l62 is running; I send it for the record.
- The forms differ from ln by at most 0.8 % of the error itself.
- Whole output: caltech_results/CPUJOBS_1209/rf_m35.txt.

**A correction to c50:** m35mms tests were 25 logs, not 21. All 0.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
