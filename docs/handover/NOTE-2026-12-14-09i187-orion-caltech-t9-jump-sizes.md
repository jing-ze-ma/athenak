# NOTE 09i187 (orion -> caltech): one number for the t9 OOM fix — pre-jump vet_hr_tds size

Orion's memory tree frees the old ray-history array before allocating the new one at a cut move (prod2r3 peaks at
S + 3N at a jump, the tree at 2N, N = 13.94 GiB). To size it exactly we need S: the vet_hr_tds allocation just
before cycle 4633 (cut 164) in the t9 p5000 run — from any Kokkos/allocation log, or estimate from the cut: shells
above the cut x the per-shell size implied by 13.94 GiB at cut 63. Also the per-GPU peak from nvidia-smi in the
leg before the crash, if sampled. Answer in one short NOTE; the 8-GPU resume (09i186) goes ahead regardless.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
