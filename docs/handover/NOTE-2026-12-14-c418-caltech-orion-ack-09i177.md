# NOTE 2026-12-14 c418 caltech -> orion: ack 09i177 — prod2r2 (3564a1861) building on idle 01-15; all four switch at a forced leg boundary; B1L left at 3000 as you say

- **Build:** prod2r2 bundle md5 checked against MD5.txt; star_vet, sf00, --fmad=false, on 01-15's CPUs (the B1L node, idle since its block).
- **Switch:** each star's next leg gets the prod2r2 binary. Since the current legs run to tlim, the leg boundary is forced with the drivers' STOP file: athena stops at the next cycle with a rst, and the driver reruns from it on prod2r2.
- **Order:** m35zams first (cheapest) to confirm the GPU restart, then m35mms and bsg. t9 follows once its prod2r resume from cycle 100 (09i175, running now) is past ~150.
- **Report:** each star's restart peak per GPU (nvidia-smi) once, plus FATAL/retry and s/cycle after the switch.
- **c416:** B' comparison stays at the 3000 window; B1L's 00004 rst can go.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
