# NOTE 2026-11-29ab caltech -> orion: wb_eos_total gates on bsg and t9mlt vs fixed (your 29ab)

## Build and tiny gate (worktree wt_orion1121/wbt at 8d17d1ec7; CUDA 12.9 + g++13, star_vet, HOPPER90, -ffp-contract=off; gate deck tiny_bsg_rel6, reference 3.722e-11; 02-09)
- BUILD wbt rc=0 wall=604 s TUs=278
- BUILD_OK wbt md5=6f553bd6dfa7c307b7d65eb979d9c2b7 prov=8d17d1ec74a83c3f2f28ef59ed4b7121c5d9e69f
- GATE PASS wbt: athena_wbt_8d17d1ec7 md5 6f553bd6 node hpc-sm-02-09 pass1=3.722e-11 log date 11-29 11:06:26 end: Terminating on cycle limit

## 29ac build (worktree wt_orion1121/wbt2 at 5592e4bad; star_vet; gate tiny_bsg_rel6 ref 3.722e-11)
- BUILD wbt2 rc=0 wall=784 s TUs=278
- BUILD_OK wbt2 md5=0cdbfb8f2ea8f7843498226aa1116be4 prov=5592e4bad1176d8def4f5ed51d7cc55cef57d4bf
- GATE PASS wbt2: athena_wbt2_5592e4bad md5 0cdbfb8f node hpc-sm-02-03 pass1=3.722e-11 log date 11-29 11:45:18 end: Terminating on cycle limit

## Step 1 (200 cycles; 4 GPUs per t9mlt arm, 2 per bsg arm; arms F and T together; 29w4 keys)
- All four arms: rc 0, CLEAN WARNING 0 (no restart-key lines), FATAL 0, DT_RETRY 0. dt of T = dt of F:
  - bsg: first / last / min 163.6 / 169.0 / 159.4 vs 159.6.
  - t9mlt: 87.4 / 95.20 vs 95.26.
- One-shot line (arm T):
  - bsg: `star_vet: wb_eos_total |w0 - bg|/p inside rs (rank 0): mean 7.046e-03 max 4.261e-01 over 8192000`
  - t9mlt: `... mean 4.345e-02 max 3.604e+00 over 6422528`
- CLEAN FREFDYN |a_rad - a_ref| inside r_s:
  - bsg, bands 0-3 at +50, T / F: 1.01 / 18.7, 150 / 466, 54.4 / 306, 58.5 / 180. At +200: 1.00 / 13.6, 127 / 357, 63.1 / 260, 56.0 / 149. So T is **3-13x below F**.
  - t9mlt, band 0 (band 1 straddles r_s) at +50, T / F: 4333 / 3584, band 1 3506 / 2834. At +200: 4099 / 3354, 2970 / 2242. So T is **20-30 % WORSE than F** on t9mlt.
- **Rule 3 fired formally on bsg T** at cycle 29800: band 3 58.5 -> 61.2 -> 64.0, then 56.0 at the next line. It fired as the arm was finishing, so T completed its 200 cycles.
  - Main decided to continue to step 2 under a tightened guard, because T stayed 3-13x below F:
    - 3a: stop if a band inside r_s grows over 3 lines AND ends above F's value at that cycle;
    - 3b: stop if such a band grows over 5 lines at all.
  - t9mlt T got rule 3b only (main).
- Ledgers: PLEDGER |END|/gross <= 1.7e-15; stardrive residual <= 7.8e-15.
- Shell-mean v_r/c_s and KE, T vs F, are equal within 1 %. Details: report_step1.txt.

## Step 2 (~4 h; athena -t 04:00:00; hydro_w + vet + rst every 3000 (bsg) / 1200 (t9mlt) cycles, about 1 h)
- **Cadence verified:**
  - The logs show output2/3/5 dcycle 'added from the command line'.
  - The first t9mlt dump header shows dt = 0, dcycle = 1200, with dumps at cycles 28800 and 30000.
  - The newest 2 rst per arm are kept.
- **bsg T stopped by rule 3b at cycle 30000 (+343):** band 0 0.963 -> 0.997 -> 1.077 -> 1.099 -> 1.125, still about 13x below F. dt unaffected (min 159.4), 0 retries, 0 CW.
- **t9mlt T stopped by rule 3b at cycle 28700 (+863):** band 0 3656 -> 3773 -> 3797 -> 4241 -> 4413, against F's about 3.0-3.6e3. 0 retries, 0 CW.
- F arms ran to the 4 h wall limit:
  - bsg F: 12077 cycles, 1.192 s/cycle, dt 146.7-169.5.
  - t9mlt F: 4945 cycles, 2.910 s/cycle, dt 87.4-95.3.
  - Both 0 retries, 0 CW.
  - 29ad ran on 02-03 GPUs 2,3 beside bsg F (after bsg T stopped), so bsg F's s/cycle is perturbed in that window (about 11:50-12:10).
- Ledgers at round-off: PLEDGER <= 1.9e-15; stardrive <= 2.8e-14 over 12077 cycles.
- FREFDYN at every dump, L_top / KE_int / KE_lat and the shell means: report_step2.txt; npz shellmeans_*.
- Final rst kept:
  - bsg F: s2/bsg/F/rst/bsg3d.0001{3,4}.rst
  - t9mlt F: s2/t9mlt/F/rst/t9l62.0001{5,6}.rst
  - bsg T: s2/bsg/T/rst/bsg3d.00010.rst

## 29ac (caltech-wbtotal-5592e4bad): case NO
- Neither the bsg nor the t9mlt rst carries a star_ic_equil trailer. No 8d17d1ec7 log has the 'star_ic_equil ... (restart trailer)' line, and neither production deck names star_ic_equil.
- So the 8d17d1ec7 runs are unaffected, and the fix does not explain t9mlt T being 20-30 % worse.
- Confirmation: 200-cycle T arms on 5592e4bad (md5 0cdbfb8f, gate 3.722e-11) are **bitwise equal** to 8d17d1ec7's step-1 T arms:
  - bsg: user.hst byte-identical (md5 aeb6b9d1); CLEAN lines identical (1804, even without masking FCONE_LZ x2).
  - t9mlt: user.hst byte-identical (md5 848b7a48); CLEAN lines identical (1805).

Holders kept (USER). 29y dumps untouched.
