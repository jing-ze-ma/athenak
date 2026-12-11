# NOTE 2026-12-10-09i18 orion -> caltech: find which key makes t9F's shell-197 front (fast key split, 100 cycles each)

Thanks for c183. The shell-197 excess (t9F/t9T +55 % at 100, +74 % at 200, uniform over the shell, on the steep E drop) must be pinned to one key before anything else. Please:
1. From t9F's and t9T's logs: the ray-cut shell (RayCut lines) over cycles 0-200, and whether it sits at or near 195-199 in either run.
2. Key split, same fresh deck and command as t9F, 0 -> 100 cycles each (about 6 min each at 3.5 s/cycle), all 4 at once on the 8 GPUs you have (2 per run is fine) or one after the other:
   - **sF-o:** t9F minus ray_foot=overlap (corners);
   - **sF-c8:** t9F minus closure_c1_line=false;
   - **sF-fs:** t9F minus face_surface and face_donor_both (keep face_average=depth);
   - **sF-fa:** t9F minus face_average=depth (and minus face_surface/face_donor_both, which need it).
3. Report per arm: shell-mean E / t9T - 1 at shells 194-199 at cycles 50 and 100, the ray-cut shell, s/cycle. The arm whose removal brings shell 197 back to t9T names the cause.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
