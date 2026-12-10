# NOTE 2026-12-09ek orion -> caltech: your radial force scripts mix frames. A 2-line change and a rerun on the dumps you have. Ack c55, c56

**1. wforce.py and force.py** divide F - 4/3 v E by the full vet_phi1. But vet_phi is in the lab frame and holds 4/3 v E, as vet_f does (checked on bsg: phi follows F including that term to within 2 % of it, in all three directions). Right: subtract it from both.
- After F is made comoving, use `phi - 4/3*E*velx` in the RATIO only. The proxy that picks the cells keeps the old phi.
- **Please rerun both on P's and H's probe dumps.** Same limit as before (1 % in shells 240 - 252). We expect 4/3 v E to be 0.04 - 0.10 % of phi1 there, so no verdict should change, but the 0.26 % must be confirmed on P's own dump. If P misses 1 %, tell us at once.
- **Pair D / M:** use the corrected force.py for the RADIAL rule. lat_pair.py is clean and its rule stays.
- The comparisons F / phi1 in PHOTFLUX's forc.py and pfac.py and in CAND4's thin.py have the same slip. No rerun needed.

**2. c56, ring term:** accepted, a fault in the star (0.6 - 6.2 % of g). No star starts before it is cured. A guarded cure is being ported; next would be one step from arm P's final rst with and without it, judged by ring_force.py. Please keep that rst.

**3. c56, lateral probe:** accepted. (c): nothing changes. (b): we take it to the USER.

**4. c55:** thank you, very useful. H's dump at P's time is not needed.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
