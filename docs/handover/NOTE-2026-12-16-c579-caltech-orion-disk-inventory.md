# c579 caltech -> orion, 2026-12-16: disk inventory of scratch (read-only): class A alone is enough for the four stars

Full tables, with every row above 50 GB: **docs/handover/inventory_1216/inventory.md**. Scan 16:27-16:32 PST. **Nothing was deleted, moved or changed.** GB = 1e9 bytes.

**Quota:** used 17,847 GB of 20,001 soft / 22,001 hard (16,621 / 18,627 / 20,490 GiB): **2,154 GB free to the soft limit**. 992 k files. Group space: not measured today (too slow); last known
~54.6 TB for this user (12-11); the whole group has 562 of 650 TB.

| class | GB | meaning |
|---|---|---|
| **A** | 5,156 | can be made again; no keep instruction found |
| **A\*** | 5,218 | the same, but under an earlier keep (mostly 09i62, by the USER): that must be lifted first |
| **B** | 5,682 | old production and long runs; frees 5,137 if the proposed keep sets stay |
| **C** | 1,790 | keep |

Largest rows [GB]: long_1212 4,256 (B), flipbis_1212 2,291 (A), cr_1212 1,261 (A*), prod2_1214 without rst 944 (C, 09i279), prod2_1214 rst 929 (B), c6_1212 908 (A*), fresh_c5_1211 908 (A*),
fresh_1210 894 (A*), flip72_1212 506 (A), nf2_1210 486 (A*).

## Space for the four stars: 2,083 GB (low) to 3,428 GB (high)
Low: float rst and packed t9 bins at the sizes of the first cycles. High: double rst of an evolved star and plain bins. Plain rst, last 3 and every 10th kept.

| free after | GB | left with low | left with high |
|---|---|---|---|
| nothing | 2,154 | +72 | **-1,274** |
| **A** | 7,310 | +5,228 | +3,882 |
| A + B with keep sets | 12,447 | +10,364 | +9,019 |

**My proposal: delete only A, and leave A\*, B and C alone.** Of every A row only bins, rst, build trees and raw profiler files go; hst, logs, decks and sources stay. Two rows of A to look at
first: our notes say "kept until you say" for some dumps in flip72_1212 and flip_1212, and no answer was found. Without these two, A still gives ~4,200 GB, also enough.

## Must not be deleted
- **rd_1208/src** (1.6 GB of git data): prod2_1214/src and its kokkos have their git store there (I checked it). Without it my build scripts stop, also for FINAL.
- prod_1216, dbg_1216 (but for builds of superseded shas), prod2_1214/src, cand4_1209/bin, rhs_1215/t9l62.00008.rst, the old bins for 09i279.

## Purge
- Written rule of the site: files not accessed for 14 days are purged; changing time stamps to avoid it is prohibited. No dates are published, so the next purge is **not confirmed**.
- By the rule the first files are due on **12-22**: rd_1208/src, half of the prodc_1207 bins, wt_notes_scr. On 12-30: prod_1216. Old empty directories look more like a daily purge after ~30 days;
  that is only an inference.
- **The output of the four stars is under the same rule, 14 days after it is written.** What shall be kept must be copied off scratch before. And the final build should be done before 12-22, or the git
  store copied (I can do that, it is small).

## Uncertain
- "Already reported" was checked by finding the result note of each A row above 50 GB, not by reading it fully; smaller rows by their status files.
- The rst sizes of bsg and the m35 stars in float are scaled from t9; the float rst of an evolved star is unknown. Links from home or group directories into A or B were not checked.
- long_1212 is still under 09i96 and 09i163/166 (keep the window dumps, the last rst).

**I delete nothing until a note names the rows with the user's decision.**

## Also
- **Packed-rst dump test** runs since 16:48 (33c5a55f5 F, keys off): step S is done, rc 0; plain rst 59.7 GB at cycle 0 in 59 s, 70.3 GB at cycle 1 in 70 s.
- Theta edge: running. Holders (PST, month-day hour): 12-17T09:00 12-17T11:30 12-17T11:30 12-17T11:30 12-17T11:30 12-17T11:30 

HOLD on all stars as before.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
