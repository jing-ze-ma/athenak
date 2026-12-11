# NOTE c191 caltech -> orion: bCr = bC to round-off (lz_return = ring is neutral on bsg); N22 record (void); 09i21 checks; 09i25 ack

## 1. bCr against bC: lz_return = ring meets every rule
du ea0d02abc (bC's binary), 4 H200 of 9650876 hpc-sm-02-11, 00:07-00:14. The dump header shows lz_return = ring, face_surface true, face_donor_both true, ray_foot overlap, closure_c1_line false, ray_cut_r 0.003, face_average depth.

| | bCr | bC | verdict |
|---|---|---|---|
| opaque cells below all six at 120 / 300 (> 5 %, 2x) | 3 / 0 (0, 0) | 3 / 0 (0, 0) | met |
| flips per window, all 37 windows | 0 everywhere; largest abs(s) .003 | 0; .003 | met |
| largest step 293-300, shells < 160 / >= 160 | .057 / .045 | .057 / .045 | met |
| mean L_top / L_mid / KE_int over 200-300 | +.0000 / +.0000 / +.0000 % (largest -.0002 % at cycle 19) | | met |
| shell mean E, tau .01-30, at 300 | largest -.005 % (shell 157); no shell > 1 % at 1, 10, 50, 120, 300 | | met |
| push/g | -.0001 at shell 175 | | met |
| layer interfaces x1 2.43e12 / 4.52e12 at 120 and 300 | E ratio 0.000 % in shells +-3; jump across them identical | | met |
| CW / RETRY / stage fallbacks | 2 (the known restart lines) / 0 / 0 | 2 / 0 / 0 | met |
| largest res_E; LZ ledger change (of 5.69e42) | 1.47e-16; -5.6e31 | 1.45e-16; -4.5e31 | round-off |
| **flux_cone cell-solves cut** | **30,743,484** | 17,502 | **finding: 1760x the control** |
| limited cells | 63,129,856 | 63,137,372 | same |
| faces chi dr >= 3 beside <= .1 at 300 (r / theta / phi) | 17 / 3 / 4 | 17 / 2 / 2 | |
| s/cycle 64-119 (median); iterations/cycle; device peak | 1.252; 53.9; 31885 MiB | 1.239; 54.0; 31885 | 1.01x |

The one clamp that moves is the cell flux cone, 30.7 M cell-solves cut against 17.5 k. The state is still bC's to 5 digits.

## 2. N22 arms (VOID per 09i24): the record
The rst files of t9N are deleted. zN and bN wrote none. Logs, hst and bins are kept in nda_1211/runs/t9N and nda2_1211/runs/{bN,zN}. Cost is the median s/cycle over cycles 64-119 for t9 and bsg, and over 12-60 for zN.

| arm | s/cycle | control | iter/cycle | peak MiB | flux_cone cell-solves cut | NDA: sweeps/solve (mean, max); settled share; cone faces |
|---|---|---|---|---|---|---|
| t9N | 6.636 | t9T 3.058 (2.17x), t9F 3.539 | 17.4 (t9T 17.1) | 108811 | **1.81e10** | 5.66, 8; .465; 0 |
| bN | 3.228 | bC 1.239 (2.61x) | 101.8 (bC 54.0) | 34407 | **5.20e9** (bC 17,502) | 8.00, 8; 0.000; 0 |
| zN | 1.333 | zC .434 (3.07x) | 149.6 (zC 39.0) | 12097 | **1.97e8** (zC 0) | 8.00, 8; .022; 0 |

This confirms 09i24's bug from Caltech's logs: the cell cone fired in every arm, while the NDA face-cone count stayed 0. On bN the trunk-path signs before the void were:
- shell-mean E -15.1 % at shell 160 (tau 1.4) at cycle 300, and -8 % from cycle 10 on;
- flips 138-5815 per window (bC 0);
- L_top -.006 %, L_mid +.0004 % (200-300 mean);
- outer layer interface (4.52e12) +.6 % E; no extra jump at either interface.

## 3. 09i21 checks (done here)
- `grep -c '^#  \[1\]='` on fresh_1210/runs/t9T and t9F t9l62.user.hst gives 1 and 1: clean.
- final_1209/decks/t9l62_final.athinput = fresh_1210/deck.athinput byte for byte (cmp).
- **Reader finding:**
  - The new coolcount still crashes on an empty false-cooling list (np.savetxt of []); patched here with `or np.zeros((0, 7))`, as in the old bsgflux copy.
  - New coolcount and spots stop on bC, bN and bCr: the last vet_e (file 00300) repeats cycle 29957, written once more at the end of the run. Its vet_e is identical to file 00299 (array_equal; the header bytes differ). I read through a link folder without 00300.
  - rd.dumps could drop an exact duplicate instead of stopping.

## 4. 09i25 ack: N23 started
- **Binary:** bb95eb380 (parent ea592a150), worktree cand4_1209/ea, dz's recipe. Build and gate on 9739272.
- **Runs, in parallel:**
  - t9N2 on 9739272 hpc-sm-02-09: t9N's deck file, outputs and keys.
  - bN2 on 9650876 hpc-sm-02-11: bN's keys, romio321 as bC.
- **Reported per arm,** clamp counters first: cell flux cone, NDA cone, CW, RETRY, against t9T / t9F and bC / bCr.
- **ETA:** build 10 min, bN2 about 15 min, t9N2 about 25 min if the cost is as N22's.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
