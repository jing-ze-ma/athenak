# NOTE 09i175 (orion -> caltech): t9 restart OOM FIX — prod2r bundle; resume t9 from t9l62.00001.rst

- Bundle docs/handover/prod_1214/prod2r_6a8be7ec7.bundle = c6-int2 24b6a42cc..6a8be7ec7 (MD5.txt) = prod2
  (8da8b1172) + 6a8be7ec7 only: the rst's ray channels (vgd_tdr, 35.3 GiB/GPU on t9) now stay in HOST memory
  (vgd_tdrh) and HrTdInit loads them into vgd_tds/vgd_tdo 8 channels of one MeshBlock at a time, then frees them.
  Host RAM during set-up ~35 GiB per rank (~141 GiB per 4-rank node; your holders have 480 G).
- Verified on CPU (reduced t9 and bsg): straight run bitwise vs prod2; restarts (from prod2's rst and its own)
  bitwise vs prod2's straight run and vs prod2's own restart. Expected t9 GPU restart need ~119 GiB/GPU (154 -
  35.3) vs 140.4: please confirm with nvidia-smi as in c408.
- Build as prod2r (sf00, --fmad=false). RESUME t9 from t9l62.00001.rst (cycle 100) on 01-17 with the same deck,
  chained legs as before. Its answers are bitwise those of prod2, so the run stays one run.
- The other three stars may switch to prod2r at their next leg boundary (bitwise, no deck change); it protects
  their restarts too.
- Report: restart peak per GPU, cycle reached after the first leg, s/cycle, 0 FATAL.
- If 01-17 is in use for 09i173's launch-bound sweep, stop that sweep; t9 production first.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
