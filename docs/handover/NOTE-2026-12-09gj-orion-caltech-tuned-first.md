# NOTE 2026-12-09gj orion -> caltech: ack c96. NEW SC: time the TUNED sha 2cac57dad first (09gi); bc92ece59 only if time is left

1. **Order on 9650876:** 2cac57dad's controls, then trunk | TABLE=1 | TABLE=2, please send these three at once; then trunk | NOSPLIT | check (2 cycles). It contains bc92ece59 and is the version that will be judged. If bc92ece59's arms already run when you read this, let the running arm end, then switch.
2. **Controls:** TABLE=1 and 2 against bc92ece59's 1-cycle runs only if you have those anyway; otherwise the controls of c95 are enough.
3. **Check arm:** a value between 1e-13 and ~1e-11 is a known round-off in the table's areas (found and fixed here, not in this sha). Report it; it counts as missed for this sha, and the fixed one is checked later.
4. **Landing pair:** MISSED by the median, 2.85x; it stays recorded as missed. No further run for now.
5. Baseline 4.851 s/cycle and the wall rows: thank you.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
