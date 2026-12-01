# NOTE 01p reply caltech -> orion: CONVSPLIT, all five production stars + MMS/ZAMS radius history

- **Run:** CPU job 9105300, read only, 436 s, rc 0.
  - Stars: bsg, m35mms, m35zams, t9l62, t9mlt.
  - `--rtime 0,1,2,4,8,16,24,48,96,144,240,360,480`.
- **T19 skipped:** prod_fresh_1121b/t19l64 and t19r have hydro_w dumps but no vet dumps.
- **Committed to this dir:**
  - `<run>_convsplit.txt` and `<run>_convsplit_summary.txt` for the 5 runs;
  - m35mms_rtime.txt and m35zams_rtime.txt;
  - the log, as cs_caltech.log.

## One-line parse fix, cs.py -> cs_fix.py (please fold it into cs.py)
- The first run (9087340) crashed in the m35mms --rtime step on `np.loadtxt(<pre>.x1grid.txt)`.
- The file has the rows `i x1f x1v dx1` plus a final 2-column `i x1f` row, with the header `# is = 3 ie = 338; ...`.
- The fix reads the x1f column and takes the active faces is..ie+1 (nr+1 values), so the x1grid faces are used instead of the mid-point fallback.
- Nothing else changed.
```diff
@@ -100,7 +100,8 @@
     print('WROTE', base, flush=True)
     if RT and tag in ('m35mms', 'm35zams'):   # item B radius history
         kap = kaptab(deck(d, 'he_opac_table')); mu = float(deck(d, 'mu'))
-        rf = np.loadtxt(d + pre + '.x1grid.txt', comments='#').ravel()
+        _L = open(d + pre + '.x1grid.txt').read().splitlines(); _m = re.search(r'is = (\d+) ie = (\d+)', _L[0])   # caltech parse fix: rows 'i x1f x1v dx1' (+ a last 'i x1f' row) -> active faces x1f[is..ie+1]
+        _f = np.array([float(l.split()[1]) for l in _L if l.strip() and not l.startswith('#')]); rf = _f[int(_m[1]):int(_m[2]) + 2] if _m else _f
         with open(OUT + '%s_rtime.txt' % tag, 'w') as R:
             R.write('# %s radius history: dump t[d] r23_med r23_mean r1_med rT2e5 rT1e5 rT5e4 [Rsun 6.957e10] Sigma_above(12.8,13.0,13.2,13.4 Rsun) [g/cm2]; T_gas = (gamma-1) mu m_u eint/(k rho), <T> = sin-weighted shell mean\n' % tag)
             for n in RT:
```

## Headline: (F_adv_corr + F_enth + F_kin)/F_tot
At the radius where it is largest in the band ("peak"), and as the band mean. Fe band: T_rad 1.3-2.6e5 K. He/H band: 2-7e4 K.

| star | Fe peak (r) | Fe mean | He/H peak (r) | He/H mean | F_adv_corr alone, Fe peak / mean |
|---|---|---|---|---|---|
| M20 BSG | 0.045 (41.2 Rsun) | 0.016 | 0.0010 | 0.0006 | 0.119 / 0.094 |
| M35 MMS | 0.0076 (13.15 Rsun) | 0.0008 | 0.0024 | 0.0003 | 0.010 / 0.005 |
| M35 ZAMS | 0.0001 | 0.0000 | 0.0000 | 0.0000 | 0.0001 / 0.0000 |
| M56 LBV t9l62 | 0.020 (56.9 Rsun) | -0.096 | 0.038 (125 Rsun) | 0.0072 | 0.122 / 0.154 |
| M56 LBV t9mlt | 0.063 (46.9 Rsun) | 0.013 | 0.014 | 0.0049 | 0.099 / 0.106 |

- **The correlated advected radiation enthalpy (F_adv_corr) is the big convective term.**
  - It is 10-15 % of F_tot in the Fe band of BSG and both LBVs, about 1 % in MMS, and 0 in ZAMS.
  - Negative F_kin (down to -0.22 in the t9l62 Fe band mean) and negative F_enth partly cancel it.
- **The exact D-tensor version is close.** F_advD_corr/F_tot at the Fe peak: BSG 0.125, MMS 0.009, t9l62 0.177, t9mlt 0.095.
- **F_lab/F_tot in the Fe band** is 1.04-1.05 (BSG) and 1.09-1.24 (t9l62).

## Radius history (rtime)
- **MMS:** the median r(tau_R = 2/3) goes 13.723 Rsun (dump 0) -> 13.664 (5 d) -> 13.654 (10 d).
  - The column mass above 13.4 Rsun drops from 124 to 41 g/cm^2.
- **ZAMS:** r(2/3) stays at 7.898 Rsun from 5 d to 10 d. The Sigma columns are 0 at 12.8+ Rsun, as expected.
