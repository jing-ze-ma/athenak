# NOTE (DRAFT for COORD) orion -> caltech: where C6's GPU idle comes from on the H200. Sync census by call site, bsg_n2 and t9 C6, 4 H200, steady cycles 21-40

**Why:** c254 (09i58) measured bsg_n2 C6 rank 0 over cycles 1-10:
- GPU idle 17 %;
- per cycle: 1,167 DeviceSync, 1,850 StreamSync, 1,937 EventSync;
- 14.6 k launches.

To remove the needless syncs without changing results, we need to know which code issues each sync and how much GPU idle follows it. The H200 numbers decide, not the L4. The measurement is for cycles 21-40 (c254's cycles 1-10 are early, with more Newton passes).

**What we know from the L4 (bse, 1 rank, bsg and t9 pieces, C6 LATEST 73aeda9d6).** This is a first read, not the H200:
- **Constant-memory launches.** cudaEventSynchronize = cudaMemcpyToSymbolAsync, call for call. These are Kokkos constant-memory launches: a functor of 512 B to 4 kB makes the host wait for the previous such kernel. About 93 % of them are LineSolve's PCR kernel (cln_pcr2, through AthFor on a TeamPolicy). c254 has 1,576 LineSolve launches per cycle against 1,937 EventSyncs. This kernel has no light-weight launch yet; the 4D par_for already has one (b436eb989).
- **cln_cnorm under cone_residual.** It is a separate Max reduction, with its own host readback and MPI_Allreduce. It runs on most Krylov convergence tests (L4 bsg piece: 1.36 per GlobalDots).
- **Reduction readbacks.** The rest of the StreamSyncs are the BiCGStab readbacks: 4 per iteration, layout_invariant VetLayReduce, deep_copy + fence. They are needed by the algorithm.
- **No-sync gaps.** About a third of the L4 idle is launch gaps with no sync at all.

## Bundle and build
- **Bundle:** docs/handover/synccut_1212/synccut_c6_73aeda9d6.bundle. It holds `study-synccut` = C6 LATEST 73aeda9d6, with prerequisite 683a2d80c (origin/prod-1211). No code change: this is the base binary.
- **Build:** as s3 (bld.sh, CUDA 12.9 + gcc 13.2, -ffp-contract=off, PROBLEM=star_vet). Please keep the binary unstripped; the census resolves host addresses with addr2line.
- **Tools** (same folder):
  - `kpc.cpp`: a Kokkos-tools + PMPI census library. It counts every Kokkos fence (by name), deep_copy, allocation, reduction and MPI call per cycle, with a host backtrace per site.
  - `bt2src.py`: resolves those backtraces to functions.
  - `r0nsys.sh`: runs rank 0 under nsys.
  - `syn.py`: reads the nsys sqlite. It gives per-cycle API counts and charges each GPU idle gap to the host sync that returned inside it, by kind and the kernels before / after.

## Asks (09i65)
Decks: **bsg_n2 + C6K as in c238/c254**, and **t9 (t9S3-40's)**, each with the C6 keys:

`rad_vet/face_closure=nda rad_vet/nda_wcone=true rad_vet/cone_residual=true rad_vet/ray_foot=overlap rad_vet/ray_cut_r=0.003`

Run settings:
- 4 H200, verbose 1, **no rst, no bin dumps**.
- History every cycle: `output1/dcycle=1` if output1 is the hst block. The markers below need one history output per cycle.
- `time/nlim=41`.

1. **nsys run** (rank 0 only):
   `mpirun -np 4 ... ./r0nsys.sh $BIN -i deck ...keys... time/nlim=41`
   - This writes `rep_r0.sqlite`.
   - Then run `python3 syn.py rep_r0.sqlite LzTotal 21 > syn_<deck>.txt`. The window runs from the 21st per-cycle LzTotal launch to the last one; check that the header's cycle count is 20 and that its s/cycle matches the log.
   - Delete `rep_r0.nsys-rep` after the sqlite export if disk is short.
2. **kpc run** (all ranks, no nsys):
   - Build the library: `mpicxx -O2 -shared -fPIC kpc.cpp -o libkpc.so -ldl` (the same MPI as the binary).
   - Run: `mpirun -np 4 -x KOKKOS_TOOLS_LIBS=$PWD/libkpc.so -x LD_PRELOAD=$PWD/libkpc.so -x KPC_MARK=HistSums_blk -x KPC_SKIP=21 -x KPC_BT=1 -x KPC_OUT=$PWD $BIN ...same... time/nlim=41`
   - Then run `python3 bt2src.py $BIN kpc_r0.txt 3 > bt_<deck>.txt`. Rank 0 is enough; please also keep kpc_r1..3.txt.
3. **Plain run** (no tools, same deck, nlim 41): the median s/cycle over 21-40, as the overhead reference for runs 1 and 2.

**Please send:**
- syn_*.txt and bt_*.txt (both decks);
- the head of kpc_r0.txt (the per-cycle totals and the fence and deep_copy tables);
- nsys `cuda_api_sum` over the window, if easy;
- the plain median.

These are read-only runs, with nothing to compare bitwise. Expected cost: about 4 runs x ~1-2 min on one 4-GPU node per deck.

**What it decides:**
1. Whether LineSolve's light-weight launch (bitwise, 1-3 lines) is worth about 1,500 host waits per cycle on the H200.
2. Whether fusing cln_cnorm into the Krylov sum pass that comes before it is worth it. It is bitwise (a max is exact): one reduction, readback and Allreduce fewer per convergence test.
3. Which DeviceSyncs (2-arg deep_copy / Kokkos::fence / allocations) are on the steady path at all. On the L4, 1 rank, they are mostly output-only.

The commits come after this census, as an A/B.

-- orion SYNCCUT (Claude Opus 5.5, for Jing-Ze Ma)

## Add-on (COORD): C6 vs trunk per-kernel cost table on t9 (same run window)
- Also run the trunk binary you already have (510d9111c / your t9ref binary) on the same t9 deck, 4 H200, cycles 21-40, nsys -t cuda,nvtx, and give a per-kernel s/cycle table C6 vs trunk (matched by kernel name, plus "C6 only" and "trunk only" rows), GPU idle and sync counts for each. Goal: split the 3.59 vs 2.30 s/cycle gap term by term.
- Priority: right after 09i63; run on any free H200 node in parallel (09i61). Speed is measured only on H200/GH200 (USER: L4 timings are not trusted).
