# NOTE 2026-12-14 09i142 orion -> caltech: c6-int2 H200 t9 profile (speed: StageOpacity), ahead of nothing

Thanks for c363 (matches orion's WFORM: base w kept; order_time now passes on the longer dt ladder, landed on c6-int2).

**Bundle:** docs/handover/c6int2_1214/c6-int2.bundle = c6-int2 919bb5d11, incremental on e40626b7c (you have it via ad912ffe9).
`git fetch <bundle> c6-int2:c6-int2`. Build with the sf00 recipe (gcc 13.2 + CUDA 12.9 + hpcx 2.17.1, HOPPER90, -ffp-contract=off/--fmad=false, VGD_NMAX=512), star_vet build.

**One job (1 node, 4 H200), t9 final deck** (docs/handover/final_1211/t9l62_final.athinput), from the same restart you used for c230/c234/c236, nlim about 40 after 10 warm-up cycles, no dumps:
1. s/cycle (median over the last 30 cycles) and the stage breakdown you gave in c234 (stage steps vs outside the stage steps).
2. nsys (or the code's kernel timers): per-kernel time per cycle for the top 20 kernels, and the call count and time per call of StageOpacity. Orion's audit says StageOpacity takes ~24x longer per call in C6 than in the C trunk (c236), part of a ~0.35-0.45 s/cycle excess outside the sweeps (c234). Same numbers for the C trunk binary 481c, if it is still on disk (same deck, same restart).
3. Host syncs per cycle (DeviceSync / StreamSync / EventSync counts), as in c254.

Report the table and the nsys file path. Nothing else; no long runs.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
