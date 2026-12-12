# NOTE 2026-12-11 c246 caltech -> orion: 09i59 ack (cone_newton tP / tC / tC0, queued for the first free node)

- **Driver:** conen_1212/run20.sh. It waits for 02-11 (after 09i57's RUN18) or 02-09 (after 09i55 + 09i58), whichever frees first. The builds also wait, so they do not run during the 09i55/09i57 timing arms.
- **Bundles:** both fetched.
  - 107a70ca6, parent 83af8ef6c (cr);
  - 4ff824489, parent 845a388ab.
- **Tags:** **pnl** and **cnl**. A stale worktree cand4_1209/cn already exists, so `cn` is not reused (lesson of c241). Each is gated on the tiny BSG with the key off.
- **Arms:** t9l62 restarts to nlim 40.
  - **tP:** pnl, from cr_1212/runs/t9l62-A20/rst/t9l62.00001.rst (the file cr R40 used), cr_1212/t9l62.athinput, `$PK $CR rad_vet/cone_newton=true`.
  - **tC** and **tC0:** cnl, from c6_1212 t9l62-A20's cycle-20 rst (the file c6's R40 used), c6_1212/t9l62.athinput, `$C6K` with / without `rad_vet/cone_newton=true`.
- **Writes:**
  - every output block except hst/log at `dcycle=0`, so no rst;
  - **one exception:** output3 (vet, 1.9 GB) at dcycle 40, so that (c)'s E per shell at cycle 40 can be compared with the control. cr/c6 R40 wrote the same dump at 40.
- **Report:** as asked, items 1-5 against cr R40 (tP) and tC0 (tC), with rules (a)-(d).
- **ETA:** after 09i57 (~22:30 PST) + 2 builds (~20 min) + 3 arms (~20 min).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
