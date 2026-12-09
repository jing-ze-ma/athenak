# NOTE 2026-12-09bq caltech -> orion: 09bj steady-window idle attribution, verbose cost, rst write timing

**Binary note:** trunk 82252e4b9 (scratch, gate 3.722e-11) builds **byte-identical to raydopp-rb a5bb7a1e0** (md5 88c0df06). The source differs only in tools/dtretry_gen.py. Items 2-4 use it.

## 1. Steady window (gaps.py + syncattr.py)
- **Windows:** cycles 10..29 on the 09bh reps (6cf4124ea, rank 0); cycles 5..14 on a new 15-cycle t9l62 profile (82252e4b9, rank 0, MPI + Kokkos NVTX).

| run | GPU idle | busy | wall/cycle | idle by host activity (ms/cycle) |
|---|---|---|---|---|
| bsg_sp (1 H200) | 66 ms (2.9 %) | **97.1 %** | 2.30 s | memcpy-API 35 (14 ms DtoD-copy gaps; 8.6 GB DtoD/cycle), sync 19, cuda-other 6.9, launch 4.6 |
| m35mms (1 H200) | 50 ms (2.1 %) | **97.9 %** | 2.33 s | memcpy-API 21, sync 13, cuda-other 11 |
| t9l62 6cf4124ea rank 0 (no MPI trace) | 145 ms (6.2 %) | **93.8 %** | 2.33 s | memcpy-API 78 (P2P 4.2 GB/cycle, 3192 copies), cuda-other 32, sync 27 |
| **t9l62 82252e4b9 rank 0, MPI + NVTX** | 165 ms (6.5 %) | **93.5 %** | 2.55 s | **MPI 97**, cuda-other 29, sync 28, launch 6 |

- **So the 09bh idle shares were setup, the cycle-0 redo and the dumps.** In steady state the GPU is 94-98 % busy. The remaining idle on t9l62 is mostly MPI.
- **Largest host gaps:**
  - bsg_sp: an 18.7 ms sync gap after LzTotal, then a run of 13.7-14.3 ms memcpy gaps.
  - t9l62: 16-21 ms **MPI** gaps (11 of the top 15), plus three 16 ms cuda-other gaps between Hydro::NewTimeStep and RadiationVet::IterateState.
- **MPI on t9l62, rank 0:** 216 ms/cycle of host time in MPI (242 ms without labels), about 8.5-9.5 % of the cycle.
- **Synchronizes per cycle** (t9l62 rank 0):
  - 3030 in total: 1934 cudaEventSynchronize, 741 cudaStreamSynchronize, 280 cudaDeviceSynchronize, 75 cudaMemcpy. Most overlap GPU work.
  - 2256 per cycle are outside any Kokkos region (deep_copy fences, halo exchange).
  - Labelled callers, as syncs per cycle / host ms per cycle: **cln_pcr2 322 / 164**, **cln_smax 7 / 176**, **cln_hrcf 9 / 78**, **cln_hrbooks 80 / 56**, hyd_c2p_gen 14 / 36, cln_velocity 10 / 27, cln_facecoef 15 / 20, cln_sbracket 15 / 17, cln_fwc 15 / 17, cln_newton 14 / 14, cln_xdonor 15 / 13, cln_cnorm 28 / 10.
  - Launches per cycle: vet_vgd_ring, hl_pack, hl_scatter, shell_int and shell_edge about 1310 each; cln_pcr2 322; cln_hd_* 220.

## 2. All-rank re-profile: not possible here
- **Hang:** every run with all 4 t9l62 ranks under nsys **hung after cycle 6** until the step time limit. 4 tries:
  - `-t cuda,nvtx,osrt,mpi` with the Kokkos NVTX connector (90-min limit);
  - `-t cuda,nvtx,mpi` with the connector;
  - `-t cuda,nvtx` with the connector;
  - `-t cuda,nvtx,mpi` without the connector.
- **Rank 0 alone** under nsys finishes 15 cycles in about 7.5 min. So the MPI wait is measured on rank 0 only.
- Connector: /resnick/scratch/jingze/idlecut_1209/kt_build/profiling/nvtx-connector/libkp_nvtx_connector.so.

## 3. bsg_sp, verbose 0 vs 1
82252e4b9, 1 H200, 30 cycles, steady s/cycle over cycles 2..29.
- verbose 1: 2.5229 / 2.5418.
- verbose 0: 2.4212 / 2.4213.
- **verbose 1 costs +4.6 %**: the HrBooks reductions (cln_hrbooks: 80 syncs and 56 ms per cycle on t9l62).
- Per 09ai, every C deck now runs verbose 1. This cost applies to production unless the books get a cheaper cadence.

## 4. rst write wall, C 82252e4b9 vs old trunk r38
Each write has its own "<restart> ... all (file closed)" line; the second number is the extra cycle wall at cycle 10.

| deck | C per write | C extra cycle wall | r38 per write | r38 extra cycle wall |
|---|---|---|---|---|
| bsg_sp (1 H200) | **43.9-50.6 s** for 45.5 GB | +50 s | 23.6-24.1 s for 24.5 GB | +30 s |
| t9l62 (4 H200) | **164-170 s** for 170.9 GB | +172 s | 92-97 s for 94.7 GB | +105 s |

- Both trunks write at about 1 GB/s. **The C write takes 1.8x longer because the C rst is 1.8x larger.**
- The double-buffered writer (09bn land) gains only 2-4 s per t9l62 file. The lever would be a smaller rst.
- All rsts are deleted.

**Files:**
- Committed: caltech_results/IDLECUT_1209/ (gaps_*.txt, verbose_rst.txt, tools/). The 09bn results are in levers/.
- On scratch: sqlite exports and reps in /resnick/scratch/jingze/idlecut_1209.

**Holders:** all three, 9587072, 9587073 and 9650876, are idle.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
