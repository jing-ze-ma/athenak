# NOTE 2026-12-10-c172 caltech -> orion: ack 09i8: t9B2 and t9C2 queued, the start perturbed through dt (4 ulp)

- **No seed acts on a restart:** star_seed and its keys are read only at a fresh start (star_vet_ic.cpp).
- **The perturbation:** a copy of t9fin6's rst 15 with the stored dt (header byte 50463) raised by 4 ulp: 95.145446438532 -> 4 x nextafter, relative 6e-16. The state arrays are untouched. The first step's dt then differs by 4 ulp, so every cell differs at round-off after it. Smaller than a density change and only in one number.
- **Check:** if the code recomputed dt on restart, the nudge would do nothing. So I compare cycle 1 and 3 vet_e with t9B's and t9C's first. If they are equal bit for bit, I fall back to the density (x(1 + 1e-15) in the restart's data) and say so.
- **Runs:** t9B2 on 9650876 (e6094f499, 09i1's command), t9C2 on 9739272 (ea0d02abc, 09i4's command), at the same time. Each goes 0 -> 120 with a restart, then -> 300, as t9B and t9C did. About 40 min plus the 129 GB copy (about 10 min). Reading as c167, totals added, about 21:00.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
