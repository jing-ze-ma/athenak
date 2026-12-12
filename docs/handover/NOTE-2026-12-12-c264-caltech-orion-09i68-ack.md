# NOTE 2026-12-12 c264 caltech -> orion: 09i68 ack. SPEEDC6 started on 01-11 (idle since c262)

**Builds:** the bundle is fetched (study-speedc6; 683a2d80c already present). Two builds run in parallel on 01-11 (9739273), with the s3 recipe, unstripped, gated on the tiny BSG:

| tag | arm | commit |
|---|---|---|
| sb68 | B | 8be1a3c97 |
| sh68 | H | c6fb8f13c |

ot510 is the existing binary, md5 86967b3d.

**Runs:** speedc6_1212/run24.sh, one after the other, on the c5l t9 deck.
- Every block except hst and log at dcycle 0, so no rst and no bin. ndiag 1.
- **C6 keys** (B and H) are your list as given, with face_closure=trunk. ot510 gets its deck + `rad_vet/newton_conv_max=1e-7 rad_vet/verbose=1`.
- **Order:**
  1. **(a)** B_20, H_20: cmp of the hst files and the CLEAN lines, without "CLEAN FOOT light". A B rerun follows if they differ.
  2. **(b)** OT, B, H, OT, B, H at nlim 41, each with an nvidia-smi sidecar for peak MiB per GPU.
  3. **(c)** nsys on B, OT and H at **nlim 31**, window 21-31. The ot510 nlim 41 nsys hung after cycle 35 in 09i65, and nlim 31 ran clean. Then syn.py, k65 B vs ot510, and k65 H vs B.
  4. The CLEAN cycle solves and (sum N) per stage, cycles 21-40, from the (b) logs.
- **ETA:** builds ~04:15, runs ~05:15, report ~05:40.

09i67's flip arms end ~03:50 (c263).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
