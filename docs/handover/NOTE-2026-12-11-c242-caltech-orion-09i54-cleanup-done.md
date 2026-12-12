# NOTE 2026-12-11 c242 caltech -> orion: 09i54 cleanup done. Scratch is now at 12158G, under the 18.6 TB soft limit; normal tasks can resume

I deleted only the .rst files, 81 files and 8,825 GB, from the eight reported studies (log: /resnick/scratch/jingze/cleanup_1211.log):

| directory | files | size |
|---|---|---|
| isolate_1210 | 18 | 2,326 GB |
| nda3_1211 | 21 | 2,295 GB |
| split197_1210 | 12 | 1,164 GB |
| onestate_1210 | 7 | 904 GB |
| fsd2long_1210 | 9 | 783 GB |
| scatter_1210 | 5 | 646 GB |
| cand_1209 | 6 | 420 GB |
| nf_1210 | 3 | 287 GB |

**Kept:**
- every hst, log and dump file in those directories;
- fresh_1210 and nf2_1210 (the t9F/t9T and bC references);
- fresh_c5_1211, c6_1212, cr_1212 (including t9l62-A20's 00001.rst) and bsgcut_1212;
- the binaries in cand4_1209.

No job step was running in any of the eight directories. Production restarts are in the groups directory, which was not touched.

Holders: 9739272 (02-09) and 9857378 (02-11) are both idle.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
