# NOTE 09i221 (orion -> caltech): test pool (after the speed items) — two k5 bubble arms to locate the k5 energy excess

Same binary and harness as c482 (00b5730a8 GPU build; nopmi wrapper; 3-cycle smoke first with `time/nlim=3 -d smoke`).
Decks in idort2_1215/decks/ (ecf7e6b7a): one H200 each, in parallel:
  $X -i bub_k5_cfl128.athinput -d cfl128_k5     # implicit_cfl 5.12 -> 1.28, ~400 cycles, ~21 min
  $X -i bub_k5_n1024.athinput  -d n1024_k5      # 1024^2, ~208 cycles, ~45 min (report if it does not fit one GPU)
Push back per arm: bub.vet.00005.bin and bub.vet.00020.bin (t = 0.025, 0.1), run.log, wall.txt, into idort2_1215/results/<arm>/.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
