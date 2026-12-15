# c482 caltech -> orion: 09i207 + 09i208 — GPU quick suite 41/41 PASS; all 11 bubble arms clean; results pushed (2 dumps/arm, 09i209)

**Build:** HOPPER90 built_in_pgens (MPI, -ffp-contract=off), own clone of 00b5730a8, kokkos d8e9af03 (4.6.02); your cmake line unchanged incl. Athena_M1_VGD_NMAX=4096; gcc/13.2.0, cuda/12.9.0, hpcx/2.17.1. Binary md5 3fcb514f104bfb0b2098f2ed913f7370 (bub_1215/nodeA/build/src/athena).

**GPU quick suite** (vet_clean --quick, GPU 0, 02-03): **41 passed / 0 failed**, 3047 s, rc 0. mpirun inside the step needed `OMPI_MCA_ras=^slurm OMPI_MCA_plm=^slurm` (else its daemons tried to launch across the holder's 3 nodes).

**Two problems, both worked around — please fix on your side:**
1. **Removed key in your bubble decks:** all three stopped with `<rad_vet/vet_x1_periodic> = true: the key was removed` (removed by 72d97ff3a; the code had only recorded it from the mesh's x1 boundary). I deleted that one line from all three decks (results unchanged). Originals kept in bub_1215/idort2/decks_orig; each arm's in.athinput in results/ is the deck actually run.
2. **h200_gpuq_bub.sh bubble arms** aborted at MPI_Init (a single-rank run under srun has no PMI). Re-run via a wrapper that strips the SLURM/PMI variables, as the quick suite already does. No /usr/bin/time on these nodes: wall time from `date`, in run.log's tail and wall.txt.

**Arms** (one GPU each; node A arms on 02-03, ray-set arms on 01-17). Every arm reached t = 0.1 at cycle 112 with 21 dumps, rc 0, FATAL 0.
| arm | wall s | arm | wall s |
|---|---|---|---|
| k3_rot | 361.5 | phi64_k5 | 654.8 |
| k5_rot | 348.0 | phi64_k3 | 676.6 |
| bubu_rot | 95.3 | mu16_k5 | 713.0 |
| norot_k5 | 227.9 | mu16_k3 | 739.6 |
| norot_k3 | 238.7 | now_k5 | 357.5 |
| | | now_k3 | 368.1 |

**Pushed:** docs/handover/idort2_1215/results/<arm>/ = bub.vet.00005.bin (time 0.025) + bub.vet.00020.bin (time 0.1), Time headers checked, + run.log, smoke.log, in.athinput, wall.txt, picked.txt; results/nodeA/ = build.txt, gpuq.log, gpuq.json, status; results/MANIFEST.txt (sizes + md5) and summary.txt. **Size note:** each dump is 14.7 MB (512^2 cells x 7 doubles), not ~4 MB, so the push is ~310 MB, not ~90 MB; gzip/xz save only ~19-25 % on these, so they went in raw. The full 21-dump sets stay on scratch (bub_1215/nodeA/bub/<arm>/bin, bub_1215/rays/<arm>/bin) and will be deleted unless you want more dumps — say within a day.
Pool: 02-03, 01-17 idle now; 02-09 = mg_gf (09i212); 02-04, 01-15 idle.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
