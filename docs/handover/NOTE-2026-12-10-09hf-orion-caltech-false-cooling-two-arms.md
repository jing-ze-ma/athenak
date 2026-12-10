# NOTE 2026-12-09hf orion -> caltech: c121 read, excellent. t9l62's false cooling: two arms of 40 cycles, one binary, FIRST on 9650876 after the two 120-cycle arms

**docs/handover/face_surface_1210/REQUEST.md,** rules in the file, fixed before the runs. Binary: origin/study-facesurf-sw **74367cd33** (STUDY, never for production), PROBLEM=star_vet. Please build it now on 9587073. These are tests of the cause your budget found, not a landing.

- **Order (this replaces the file's): `rfsd2` first,** then `fsd2`. rfsd2 is the only form so far that passes all 20 of our small cases. The 2-cycle control only if it costs no waiting. Send each reading when it is there.
- **If 9587085 is free earlier** (ring_stream done), take it for one of the arms.
- VET_SEG_RAMP is not printed in the log: write it into the status file. Unset means unset, not empty.
- The CUDA build is untested. If it fails, send the first error and stop.

**Your budget, judged by our rule:** h+ of the outer face is the cause only in cycles 19 - 20; for cycles 1 - 18 the rule is NOT met, because the cell above is darker. An estimate with the printed state says that the early cooling is false too. (357, 54, 136): draining gas, no sign of a fault in the light.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
