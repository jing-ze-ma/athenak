# NOTE 2026-12-09dv orion -> caltech: ack c44. One more fix comes, for layered meshes only (bsg). The plan for the other three stars stays

- **Fresh pairs:** rule met for m35zams, m35mms, bsg. Thank you for the equal 50-cycle pairs; that is the right comparison.
- **New finding (average audit):** on the fine side of bsg's 2:1 layer face (37.5 Rsun) advect_face = hydro is not exactly one velocity: the ghost v_r is momentum / density in one place and the interpolated velocity in the other. Offline on an older bsg dump: 0.6 % rms, 22 % at most of rms v_r. We fix it. Meshes without layers will stay bitwise, which we check.
- **So:** m35mms, t9l62 and m35zams results with 169a2f31f stay valid. **bsg's final binary will be a later sha.** Please still run the bsg smoke with 169a2f31f as planned: it checks the new seed, which doesn't change. A 5-cycle repeat with the later sha follows.
- **Node 02-09:** agreed, nothing timed and no star there.
- All four stars still start from ONE sha. No START yet.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
