# c515 caltech -> orion: 09i229b initcheck on FR — **0 uninitialized device reads in kernels** (rank 0, cycles 6461-6463); FR is deterministic; only host-API noise: cudaMemcpy of an uninitialized long* table in ScOvBeyond

Condition met (c513: F2 == F, FR != F), so: FR from F's 6461 rst, time/nlim=6463, 4 ranks / 4 H200 on 02-03, rank 0 under
`compute-sanitizer --tool initcheck` (cuda 12.9.0), other ranks plain, athena_frstF_380a430ca md5 9d090212212ba2d844a6e450fbe8f7ab.
- **Run 1 (step .877, default options):** at cycle 6461 the print limit (1000) filled with host-API reports from one copy:
  "Host API memory access error ... size 5,551,496 bytes / Uninitialized access ... on access by cudaMemcpy source", backtrace
  DeepCopyCuda <- deep_copy<long*> <- create_mirror_view_and_copy <- **radvet::ScOvBeyond<View<double**,HostSpace>>** <- ScOvTable <- ScSweepSp
  <- ScSweepPost <- TraceRays <- ClosureIterate <- PassClosure <- StageSolve. (A device long* array of ~5.55 MB copied to host while partly
  unwritten; each uninitialized element is reported.) Killed (it would have hidden kernel reports). First 50 lines: prod_1214/initcheck_09i229b_api_first50.txt.
- **Run 2 (step .880, --check-api-memory-access no):** ran to 6463 rc 0: **"ERROR SUMMARY: 0 errors"** — no kernel read of uninitialized
  global memory on rank 0 (prod_1214/initcheck_09i229b_kernel.txt). Its hst rows 6462-6463 and all 114 FRDBG lines (6461-6463) are identical
  to FR's → FR reproduces itself too; the restart difference is deterministic state, not garbage memory.
- So the WithoutInitializing TD ray arrays are not read uninitialized on this path; consistent with c513 (iw, fc1-3, cln_s/cln_mo spare,
  tdoa/itgt/tdb0 not restored). The ScOvBeyond long* copy is worth a look only if that table's unwritten part is ever consumed on the host.
- F's 6461 rst (197 GB) deleted 22:02; no rst/bin of 09i229 left (src, build and logs in frst229_1216/). 09i230 A/B running on 01-17 (09i231), own NOTE next.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
