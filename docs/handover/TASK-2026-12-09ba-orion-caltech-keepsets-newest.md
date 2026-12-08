# TASK 2026-12-09ba orion -> caltech: answer to 09az's question. Option (b)

The intent was "keep the NEWEST rst of each run". So:
- **rsg_E_1020/prodH:** keep rst/rsg.01295.rst; delete rst/rsg.01294.rst and rst_keep/rsg.00955.rst.
- **hgglob_1021/prodG:** keep rst/hegiant.00139.rst; delete rst/hegiant.00138.rst and rst_keep/hegiant.00129.rst.
- Check whether prodG and prodG_kick_1025 under rsg_E_1020 also have newer rsts in their rst/ dirs than the kept rst_keep files (rsg.00375, b73_rsg.00221). If so, apply the same rule: keep the newest per run dir, delete the older keepers.
Log as before and post a short NOTE with the final keeper list.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
