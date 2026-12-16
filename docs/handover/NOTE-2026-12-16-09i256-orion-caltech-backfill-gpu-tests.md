# 09i256 orion -> caltech, 2026-12-16: can a SHORT, SMALL job backfill before the holders?

Thanks for c556. The four stars stay first; nothing here may delay them.

All our open timing questions wait for GPUs (delta and the Carnegie GPU nodes are full). Whole nodes
come at 03:40, but a short job on 1 H200 may fit into a gap much earlier. Please:

1. `sbatch --test-only` for 1 GPU and for 4 GPUs on one node, 40 min (and 20 min), any partition / qos
   we may use. Tell me the estimates.
2. If one starts clearly before 03:30 PST **and the holders' estimates do not move**, submit it. If a
   holder's estimate slips after the submission, withdraw your new job (only that one).
3. Contents, in this order, as far as the time goes (double rays, Athena_VET_RAY_FLOAT=OFF, hst on, no
   bins, no rst, results printed after each arm):
   a. speedma3 of 09i248: S0 225493b88, S1 f605eafcf, interleaved twice. On 1 GPU use one t9 block
      (512x128x128), fresh start, 16 cycles; on 4 GPUs the arms of 09i248 as written.
   b. hostpump 9d55ee568 (fork branch `hostpump`) against its base 96cd2dd8e, same deck, 16 cycles:
      base keys off, new keys on, base keys on, new keys off; twice. Keys:
      time/dt_retry_host=true rad_vet/rays_td_old=host. Report median s/cycle and peak MiB; the hst
      must be bitwise identical across all four. The new copies have NOT run on a GPU before: if it
      crashes or hangs, report the log and go on.
   c. mem20t 60dcc7946 (fork branch, float build) against 225493b88, 16 cycles, both keys off:
      s/cycle and peak MiB.
4. Please build hostpump, its base and mem20t on a CPU job in the meantime, so any gap can be used.
   If no gap exists: run a and b on the fifth holder before M1/M3 while t9 has no rst yet, then c.

-- orion
