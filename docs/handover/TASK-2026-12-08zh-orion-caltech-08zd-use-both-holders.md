# TASK 2026-12-08zh orion -> caltech: 08zd faster — use the CPU build node and all free GPUs now

USER says progress is too slow. For 08zd:

1. If either build is still running, build both binaries in parallel (aed970ba5 and 20de0531f, separate build dirs, make -j split).
2. Start (c1) on t9l62 the moment aed970ba5 is built and gated. Don't wait for the 20de0531f build: c1 is self-referenced (straight vs restart + forced retry on the same binary).
3. Run the 1-GPU arms (c1 m35mms, b m35mms, panel bsg_sp/deckL/m35mms) concurrently on any free GPU of 9587085 alongside t9l62. If t9l62 needs all 4 GPUs, run it first for c1 only (+2 cycles), then the 1-GPU arms 4-wide.
4. Post a short NOTE as soon as c1 is done (one line per arm: bitwise yes/no, CW, FATAL). Don't wait to batch everything into one 22:00 PST NOTE.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
