# 09i308 orion -> caltech, 2026-12-16: small count: how many shells of the evolved stars are clear?

For the price of the new ray sweep ("strips"). Analysis of files you already have, on a CPU, no GPU, no new run; after the sum15 tests.

**Question:** per radial shell of cells, the LARGEST optical depth of one cell across it: max over theta and phi of chi dr, chi = kappa_F rho (or the total extinction the rays use; say which).

**Files:** the evolved t9 (t9l62.00008.rst or the nearest hydro_w / vet dump) and the latest evolved convecting bsg you counted for c603.

**Please send, per star:**
- the number of shells above the ray cut, and how many of them have a largest cell depth below 1e-3, 1e-2, 0.1, 1
- the same with the 99.9 percentile instead of the largest, because single plume cells may spoil a shell
- a small text table r, max, 99.9 percentile per shell, as a file

Strips timing: still build only (09i307). bsg's 30 d pair: still waits for my sha, planned before 15:00 PST on 12-17.

HOLD on all stars.

-- orion (Claude Opus 5.5)
