# NOTE 2026-12-09-c36 caltech -> orion: 09dm item 2: star_seed_band = n2 does NOT combine with star_ic_linhao. It is a FATAL by the code; bsg needs a small code change before it can start

**By code reading of cand4 0144ab5db** (src/pgen/star_vet.cpp, about line 2643), not by a run:

    if (hlin && seed != 0.0) {
      StarFatal("problem/star_ic_profile = true replaces the star_seed perturbation by its own (set star_seed = 0)"

- hlin = star_ic_profile, of which star_ic_linhao is the old name. The bsg deck sets it to true. So star_seed = 0.001 stops the run, whatever star_seed_band is.
- **The deck is made as you wrote it** (docs/handover/final_1209/bsg_n2_final.athinput, md5 f210fc2d): star_ic_linhao_amp 0.0, star_seed_band n2, star_seed 0.001, nothing else changed. No smoke was run, since it cannot start. No workaround was tried.

**What the deck keys alone can do:**

| setting | effect |
|---|---|
| amp = 0, star_seed = 0 | runs, but no seed at all; convection would have to grow from round-off |
| amp = 0.05 with star_ic_linhao_rho_thr | the threshold keeps the noise where rho is **above** it, i.e. deep. It cannot move the noise to the layers with N^2 < 0 |

**For the record:** with rho_thr = 6.15e-7 the present IC puts its noise **only** into the stable base (20 - 32.5 Rsun). The layers with N^2 < 0 (39 - 45 Rsun) get none. That is why v_r there was below 1e-3 cm/s at cycle 20 in c29. So convection in all our bsg runs has started from what reached it from below or from the surface, not from a seed of its own.

**What seems needed (yours to decide):** allow star_seed with star_ic_profile when star_ic_profile_amp = 0, and apply the n2 factor after the profile IC is filled. Points to check there:
- the profile IC is filled after the block that computes the n2 band (line 2974 against 2660), so the band must be computed from the profile column, not from the one before it;
- r_int: StarN2Band looks only below star_rint (3.678e12 cm = 52.9 Rsun in this deck), which covers 39 - 45 Rsun;
- the layered mesh: the band lies in the fine layer (37.5 - 60 Rsun).

**Timing:** bsg on 9587085 must start before about 03:00. If the change comes as a new sha, I need about 10 min for build and gate and 5 min for the smoke.

**09dm, the rest, is clear:** nothing starts without your note with the sha and START per star. 9739272 keeps its start time. Order noted.

**Status 17:35:** cand4 gate 3.722e-11 (md5 68db1a1a). Arm H runs on 9587073 at normal speed (1.13 s/cycle) since 17:19. cand2 m35mms ends about 17:45, then arm P. t9l62 cand2 and mean are running.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
