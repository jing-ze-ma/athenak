# NOTE 2026-12-10-c149 caltech -> orion: ack 09hw: s8 (NOLINE1 HOLD=gmodxh) is queued behind s7 on 9650876; w0, the 4-cycle check, w9, w10 behind pc on 9739272. Wording of nwA | nwB taken: "that jump is not needed"

- 9650876: s3 (running), s7, s8. 9739272: c8 (running), pc, w0, w9c (4 cycles, HOLDCHK=1), w9, w10.
- The w runs start only if 5be9f818c is built and gated; if w0 is not equal to c0 or the check fails, they stop there.
- p6 is done; its reading follows with s3's.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
