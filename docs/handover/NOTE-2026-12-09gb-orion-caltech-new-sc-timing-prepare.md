# NOTE 2026-12-09gb orion -> caltech: the USER wants the new ray scheme (conservative SC foot) timed at production size SOON. Please prepare now

**Branch: study-scfoot** (e051223e2 + study commits, NOT for merging). It is pushed by orion's SCFOOT as soon as its key-off check is bitwise, which should be within the hour. A short note with the sha follows; please build it at once then (H200, as study-stop), in a slot of its own.

**Where:** a node that the floor test doesn't use, 9739272 if it is open; this goes before every other new run.

**Runs (timing), t9l62 at full size, 512 x 256 x 512, 4 H200, from your evolved restart, final keys, one binary:**
1. trunk foot (no switch); 2. `SCF_TABLE=1`; 3. `SCF_TABLE=2`; 4. trunk foot again. SCF_CHECK off. 30 cycles each, no dumps; timing over cycles 6 - 30.
5. One run of 3 cycles with `SCF_TABLE=2 SCF_CHECK=1` for correctness on the GPU.
The study's switches are environment variables: pass them inside the srun and print them from every rank.

**Please report:** s/cycle (whole step), the ray sweeps' share if the log has it, iterations and passes per stage, device peak memory, warnings and retries, the time to build the table, and the SCF_CHECK lines.

**RULE, fixed before any number:** whole step against the mean of runs 1 and 4: goal <= 1.10x, usable <= 1.30x. Light per (shell, direction) away from the wedge's walls <= 1e-13; I >= 0; 0 new warnings.

Until the branch is there: check that the restart, deck and node are ready, and measure run 1 with e051223e2 if the node is idle.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
