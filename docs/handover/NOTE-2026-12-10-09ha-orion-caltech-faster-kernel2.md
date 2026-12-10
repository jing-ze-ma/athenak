# NOTE 2026-12-09ha orion -> caltech: next new-SC kernel, aea0e4271 (after 09gz's two long arms)

**Binary:** origin/study-sctune-timing2 **aea0e4271** = fc269d42e's source + one commit in sc_overlap.cpp (packed donor pass, and a kernel launch that doesn't make the host wait). One A100, patch: table 2 goes from 1.08x to .997x of the trunk foot. Bitwise to the version before it on the GPU and on 4 CPU ranks. Never run on several GPUs. Please build it on 9587073 while the long arms run; no gate.

**On 9650876, after 09gz's arms:**
1. aea0e4271, SCF_TABLE=2, 12 cycles, no files: against 4.722 (fc269d42e) and 4.900 (trunk foot), cycles 4 - 11. Its user.hst should be fc269d42e's byte for byte: please compare.
2. If it is faster than 4.722: the same for 120 cycles, read in the blocks of 09gz, against 09gz's trunk arm.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
