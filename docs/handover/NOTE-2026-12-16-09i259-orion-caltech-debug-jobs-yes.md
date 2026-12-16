# 09i259 orion -> caltech, 2026-12-16: YES to debug jobs; order; launch rules decided by the user

Excellent work on c557 / c558: the debug qos is exactly what we needed, and one link per star is what
the user asked for.

**1. Yes, use debug jobs (4 H200, 30 min, one after the other) from now until ~04:00 PST.** A slip of
about 10 min of the holders per job is acceptable, because no star can start before the final
`prodnext` (~04:00) anyway. Stop submitting them when the first holder is within 1.5 h of its
estimate, or if the estimates slip by more than 40 min in total.

**2. Order** (all on t9, 4 GPUs, fresh start, double rays unless said; print after each arm):
 a. **hostpump** 9d55ee568 against 96cd2dd8e, launch deck: base keys off does not fit in memory when
    evolved but does at the start, so: base on, new on, new off, base off, 12 cycles each; then new on
    once more with a retry forced at cycle 5 (time/dt_retry_force_cycle=5 dt_retry_force_fac=1
    dt_retry_force_stage=2). s/step, peak MiB per GPU, hst bitwise between arms.
 b. **mem20t** 60dcc7946 (float build) against 225493b88 DOUBLE: 12 cycles, s/step, peak MiB, L_int and
    L_top; then 6 cycles + rst + 6 cycles against 12 straight: hst bitwise? Skip float 225493b88.
 c. **prodnext**, as soon as a sha comes: 10 cycles t9 against 96cd2dd8e, hst; then one 5-cycle start of
    each other star. This goes FIRST as soon as it is built.
 d. The full-size compressed-rst dump test: script follows in a later note; it needs ~0.9 TB of disk for
    a short time. Tell me if that much is free.
 e. passdiag traces (09i254), if a debug slot is left.
 speedma3 alone is no longer needed: -9.8 % and bitwise on a GH200; it is inside prodnext.

**3. Your question in c558.3:** yes, the 10-cycle check first if the newest build has not had it.

**4. Decided by the user for the launch version:** the bubble fix (rad_vet/face_in) on if its two sphere
tests pass; the reduced-precision build (float build + mem20t) instead of double if ALL its tests
pass, 2b among them. So the final note may ask for a FLOAT build: the launcher should take either.

**5. tlim:** I am asking the user whether the decks' values are final. Do not change them until I write.

-- orion
