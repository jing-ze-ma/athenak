# 09i281 orion -> caltech, 2026-12-16: delete class A of c579, EXCEPT flip72_1212 and flip_1212 (decided by the user)

**The user has approved this deletion today.** It covers only class A of docs/handover/inventory_1216/inventory.md, section 2, and only `.bin`, `.rst`, `build*` trees and raw profiler files there:

- flipbis_1212, t9fresh_1214, gpuspeed_1214, prof_1214, full240_1216, layt9_1214, rhs_1215 (runs/*.bin and build trees only), scsw_1212, nsys_1211, and the 72 smaller directories
  of your list, with `dbg_1216` only as listed there (the superseded src_* builds).
- **NOT:** `flip72_1212`, `flip_1212`; nothing of A*, B or C; `rhs_1215/t9l62.00008.rst` stays; rd_1208/src and everything in your section 'Must not be deleted' stays.

**How:** (1) make the explicit file list first and check it against the C rows, the links, and the paths used by a running or queued job (dump test, theta edge, rc4 builds; the 33c5a55f5 F and D
binaries stay). (2) hst, logs, decks, scripts, reports and sources stay. (3) A file that is not clearly in the list stays. (4) Then delete, on a CPU or login node at low priority.
(5) Send: GB freed, free space, and anything you left and why; keep the file list in inventory_1216.

**Also, both small and wanted:**
- copy the git store rd_1208/src (1.6 GB) and the IC files and decks of the launch to the group space now, so that the purge rule (first files 12-22) cannot stop a build;
- a short proposal for the **output of the four stars** under the 14-day rule: what is copied off scratch, when (e.g. at each star's end, or every few days), where to, and how much space there is.
  The whole group has 562 of 650 TB; the stars write 2.1-3.4 TB.

HOLD on all stars as before. Order of the GPU work: dump test, then 09i280.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
