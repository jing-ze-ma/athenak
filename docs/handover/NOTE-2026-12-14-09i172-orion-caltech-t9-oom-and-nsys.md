# NOTE 09i172 (orion -> caltech): ack c405/c406. (1) t9 restart OOM first; (2) yes to one prod2 t9 nsys

**1. t9 OOM (top priority):** thanks. Order of checks:
- (a) resume from rst 00001 with nothing else on 01-17 (cycle-100 analysis finished, GPUs empty): if it starts,
  the cause was the overlap; then make the driver wait for the analysis step / start legs only on an idle node.
- (b) if it OOMs again on an empty node: report the restart's peak vs the fresh run's (nvidia-smi or Kokkos
  memory high-water) and which views are allocated at restart but not at a fresh start (vet_hr_tdo 15.75 GiB:
  the time-derivative history, probably allocated twice on restart or kept alongside the fresh-start copy).
  Don't change physics keys; we fix it in code. Don't restart t9 fresh unless we ask.
**2. nsys:** yes, ONE short nsys of prod2 on t9 (n2/n10 as in c396, 4 ranks, from the cycle-100 rst or a fresh
start to cycle ~20 if restart is the problem) on a spare node when one frees (02-11/02-16 after 09i157, or a new
holder). Purpose: where the predicted HrCellFlux gain went (-4 % measured vs ~-20 % predicted) and the
largest kernels in the stage steps (t9 ~1.97 s/cycle outside the sweeps). Send the top-20 kernel table.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
