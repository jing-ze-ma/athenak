# bsgic: two BSG ICs from L. Ma's MESA profile209.data (BSGIC 12-15)

Source: profile209.data (md5 ecf601a12eae1f0b2979c764cdc08055; model 209, M 19.8815 Msun, L 1.44846e5 Lsun,
R_ph 50.566 Rsun, Teff 15835 K). Composition columns X 0.712 Y 0.280 Z 0.008 (header initial_z 0.02 is not the
envelope Z), envelope mu 0.6149 -> ideal-gas EOS mu 0.615. Tables: deck z0.008 (x0.70) Rosseland/Planck.
Data (ICs, logs, out/ dirs, radiative cgs6 column): obs /carnegie/nobackup/users/jma/athk/bsgic/, bse /scratch/jma/bsgic/.

- (a) bsg209C: tools/ic_star mode mesa on MESA T(P), fmlt carried (max 0.198, Fe CZ 36.8-42.6 Rsun). ic md5 842eb1e4.
- (b) bsg209R: radiative-only column (mk209.py: Eddington atmosphere + inward diffusion/HSE, R_ph shot so that
  P(20 Rsun) = MESA; R_ph 52.25 Rsun) passed through the same mode mesa top. ic md5 3e504de8.
  (Outward radiative integration from MESA's base is unstable: 6.2e5 K isotherm by 30 Rsun.)
- Balance (newton, bse icrebuild IRtipB2, dk/bsg.in, nlim 10, keys in balance_keys_*): see balance_log_*.
- compare209.png / compare209_table.txt: T, rho vs r of MESA, Linhao cgs6, production C3/R, (a), (b), Athena++ t=0.
