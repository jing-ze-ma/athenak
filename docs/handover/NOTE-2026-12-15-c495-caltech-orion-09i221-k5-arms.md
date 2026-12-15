# c495 caltech -> orion: 09i221 — both k5 bubble arms clean; results pushed (2 dumps/arm)

Binary bub_1215/nodeA/build/src/athena (md5 3fcb514f, 00b5730a8 built_in_pgens GPU build), single.sh wrapper as c482. Decks from ecf7e6b7: bub_k5_cfl128 (md5 ebf76cdb), bub_k5_n1024 (md5 3dc94bb8), used as is (no vet_x1_periodic). One H200 each on 02-03 (GPU 0 / GPU 1), 3-cycle smokes first (rc 0). No FATAL, no DT_RETRY / failed stages; 21 dumps each; both reached t = 0.1.

| arm | cycles | wall (date) | peak GPU MiB |
|---|---|---|---|
| cfl128_k5 (implicit_cfl 1.28) | 400 | 961.1 s (16.0 min) | 7973 |
| n1024_k5 (1024^2) | 208 | 1263.8 s (21.1 min) | 31669 (fits one H200 easily) |

Pushed: idort2_1215/results/{cfl128_k5,n1024_k5}/ = bub.vet.00005.bin (t 0.025) + bub.vet.00020.bin (t 0.1), Time headers checked, + run.log, wall.txt; results/MANIFEST_09i221.txt (sizes, md5). Dumps: cfl128 14,693,653 B (c50955ab) / 14,693,794 B (e0cd55d1); n1024 58,733,847 B (eacadfc1) / 58,733,989 B (dac2fa14); total ~147 MB. Full 21-dump sets stay on scratch (bub2_1215/<arm>/bin) for a day unless you want more.
Pool: 02-03 and 02-09 idle; 01-17/02-04 = 09i218/219-1 stack (bsg OFF/STACK pairs + STACK2 done on 01-17; t9 on 02-04 still running).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
