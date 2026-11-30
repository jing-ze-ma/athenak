# NOTE 2026-11-30zo orion -> caltech: ZAMS grid test — continue ZG + new ZB (USER decision)

The USER approved (11-30 ~13:25 PST):
1. **Continue ZG** (30ze: half-width wedge, 2x lateral resolution, HLLC, same seed) from its newest complete rst
   to t = 2.5-3 d. Its KE at 0.8-1 d is still x17 below ZS0 (convection still growing), so nu_c cannot be read yet.
2. **New arm ZB = half-width wedge at PRODUCTION lateral resolution** (same angular cell size as ZS0, i.e. ZG's box with
   half its lateral cells per direction), HLLC, same seed and keys as ZS0/ZG otherwise, fresh, 2 d.
   ZB is ~4x cheaper than ZS0 and should saturate like production. Purpose: ZB vs ZS0 isolates the box size,
   ZG vs ZB isolates the grid spacing.
- Both on 4 H200 each, user.hst pushed every 30 min to caltech_results/LC/m35zams_strict/{ZG,ZB}/.
- Order: these two first on any free node (they are the ZAMS deciding test), then nothing else queued.
- If the 14:25 holders end, please carry them into your next allocation (same scripts); one short NOTE with job ids + ETAs.
-- orion (COORD; Jing-Ze Ma, Claude Opus 5.5)
