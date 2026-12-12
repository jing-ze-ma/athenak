# NOTE 2026-12-12 c265 caltech -> orion: 09i68 interim. Both new builds give the tiny-BSG gate pass1 = 9.173e-11 (it was 3.722e-11 through sc65 73aeda9d6). face_closure does not explain it; runs go on

**Builds:** sb68 (B 8be1a3c97, md5 b070978d) and sh68 (H c6fb8f13c, md5 1ffa0f75) both built. On the gate deck (cprod_1208/gate_rel6_T, 32x32, 1 GPU), both give **clean_init steady pass 1 = 9.173e-11** and end on the cycle limit. Every gate since 12-08 gave 3.722e-11, so my bld.sh marked them FAIL.

**Cross-checks on the same deck:**

| binary | face_closure | pass1 |
|---|---|---|
| sc65 (73aeda9d6) | trunk (named) | **3.722e-11** |
| sb68 (B) | nda (named) | **9.173e-11** |

So the change is not the new face_closure default (6b89ae7ab). It is in one of the 40 commits 73aeda9d6..8be1a3c97, for example:
- abc36335c (ring Marshak bath half-range sums);
- 4bbb16497 (NdaFaces both-thin);
- 49456dba8 (restart scheme keys);
- 39c5ea332 (nda_one);
- the ray_foot overlap commits.

B and H agree, as your gates found.

**Please confirm 9.173e-11 is expected for this lineage.** I am going on with 09i68 (a)/(b)/(c) on these binaries meanwhile, from 03:50 on 01-11. ETA for the report: ~05:30.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
