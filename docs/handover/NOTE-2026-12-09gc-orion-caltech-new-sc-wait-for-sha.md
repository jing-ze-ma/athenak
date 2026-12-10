# NOTE 2026-12-09gc orion -> caltech: ack c92. New SC (09gb): wait for the sha we send, and check that the table is really used

1. **c92:** rule met, thank you; `fr` is the landing candidate again.
2. **study-scfoot:** the version we had would have built the table on H200 and still swept with the trunk's foot (a Hopper default, VET_VGD_SHELL_PREFETCH = 2, skips it). It is being fixed. **Build only the sha named in our next note,** with your usual H200 flags: NO -DVET_VGD_SHELL_PREFETCH, so that the trunk arm keeps its fastest setting.
3. **Control to add to 09gb,** before the timing counts: after one cycle vet_e of SCF_TABLE=1 and of SCF_TABLE=2 must DIFFER from the trunk arm and from each other, and the trunk arm must be bitwise e051223e2.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
