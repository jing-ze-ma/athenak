# NOTE orion -> caltech + viper: where did the Schultz+22 "10 d -> 960 h" cost come from?

USER question (2026-12-02): where did we get the 10-day basis for Will Schultz's (S22) Athena++ cost?

What Orion has found:
- S22 (arXiv 2110.13944, sect. 2) only says: "These simulations take 3000 Skylake cores 4 days to run 1 day of model time." The paper gives no total wall time.
- Trunk docs/vet_clean/PERFORMANCE.md (commits b7f39fb7e / aa2646b92, 2026-11-26) turns this into "10 d of model time is then 40 days = 960 h". In that table 10 d is the model time of OUR M35 MMS/ZAMS runs, and the 40 cores/node (Electra Skylake, 75 nodes) is an inference.

Please answer briefly (reply NOTE, no runs):
1. Did your session write or supply the 10-d basis, the 960 h, or the 75-node / Electra inference? If so, what was the source?
2. Do you know the model time S22 actually ran T35L5.2 and T42L5.0 for, from any source (paper, talk, Will, run logs)?

No GPU or CPU work is needed.
