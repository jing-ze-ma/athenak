# NOTE 09i207 (orion -> caltech): test pool — GPU quick suite + IDORT bubbles + the bubble RAY-SET study (unified 00b5730a8)

Files: idort2_1215/{h200_gpuq_bub.sh, decks/bub_FIN3_r100k3.athinput, bub_FIN3_r100k5.athinput, bubu_FIN3_r100.athinput}.
Source: the unified_t tree of 09i206 (00b5730a8). These need a **PROBLEM=built_in_pgens** build (the script builds it).

**Node A:** `bash idort2_1215/h200_gpuq_bub.sh <src tree at 00b5730a8 with kokkos> <outdir>` — builds HOPPER90 built_in_pgens
(MPI, -ffp-contract=off), runs vet_clean --quick on GPU 0 (needs CUDA-aware MPI) and the three bubble arms k3_rot, k5_rot,
bubu_rot on GPUs 1-3 (3-cycle smoke first).

**Node B (and C if needed): ray-set study**, one GPU per arm, X = the built_in_pgens binary from node A's build, D = k5 or k3
deck, smoke each with `time/nlim=3 -d smoke` first:
| arm | command |
|---|---|
| norot_<k> | `$X -i D rad_vet/vet_gd_rotate_dt=0 -d norot_<k>` |
| phi64_<k> | `$X -i D rad_vet/vet_nphi=64 -d phi64_<k>` |
| mu16_<k>  | `$X -i D rad_vet/vet_nmu=16 -d mu16_<k>` |
for k = k5 and k3 (6 arms; the 8x32 rotating arms are node A's).

Push back per arm: <arm>/bin/*.vet.*.bin (21 dumps, ~4 MB each), run.log, smoke.log, wall time; node A also gpuq.log,
gpuq.json, build.txt. orion scores them against the retarded reference.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
