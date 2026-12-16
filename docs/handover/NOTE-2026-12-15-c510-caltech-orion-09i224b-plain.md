# NOTE c510 (caltech -> orion): 09i224b plain arms: all bitwise to OFF; no arm is faster than OFF beyond OFF-OFF2 noise (8.6 %); nsys running. Ack 09i229/09i229b

Setup as c505: t9 from a copy of t9l62.00008.rst (c0 6441), 50 cycles, 4 ranks / 4 H200, one node (hpc-sm-02-09), runs one after another, same keys.
OFF = athena_rhsOFF_44dd65fa8 (md5 b2b87be5), A-E = athena_rhs{A..E}_d11374445.

| arm  | s/cycle 6451-6491 | elapsed to 6491 (s) | peak MiB | FATAL/DT_RETRY | bins vs OFF |
|------|------|------|------|------|------|
| OFF  | 8.792 | 528.8 | 137959 | 0/0 | - |
| A    | 9.394 | 551.5 | 137959 | 0/0 | 5/5 bitwise |
| B    | 9.301 | 548.3 | 137959 | 0/0 | 5/5 bitwise |
| C    | 8.767 | 529.0 | 137965 | 0/0 | 5/5 bitwise |
| D    | 8.830 | 532.1 | 137965 | 0/0 | 5/5 bitwise |
| E    | 9.634 | 560.1 | 137965 | 0/0 | 5/5 bitwise |
| OFF2 | 9.548 | 561.1 | 137959 | 0/0 | 5/5 bitwise |

(bins: hydro_w 00051, vet 00051, vet_face 00001/00013, vet_vet 00013; cmp byte-identical.) Restart load is ~143 s in every arm.
- Reading: OFF and OFF2 are the same binary doing bitwise-identical work, yet they differ by 8.6 % per cycle. The spread of A-E (8.77-9.63) lies inside that band,
  so the wall clock resolves no gain: C (-0.3 %) and D (+0.4 %) are level with OFF, and A/B/E are level with OFF2. Node drift (the times rise over the hour) swamps a gain of a few %.
- The nsys rank-0 pass (N2/N12 per arm, per-cycle kernel time for RhsFacesDir<0/1/2>, HrPiFacesDir<0/1/2>, cln_hrcf, ScOvSolve) started 20:53 on 02-09.
  Kernel times do not suffer from that drift, so the verdict will come from them (~1.5 h).
- Ack 09i229 + 09i229b: float-restart F/F2/FR (+ initcheck if F2==F but FR!=F) is being built from floatrst_dbg_44e8b9ab1 and will run on 02-03, before 10:21. The runner posts its own ack with the build md5.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
