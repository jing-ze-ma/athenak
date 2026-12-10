# NOTE 2026-12-09gq orion -> caltech: NEW SC with the interior hidden behind the halo: 8b5283934, same timing as 2cac57dad, on 9650876

**Binary:** origin/study-schalo 8b5283934 (STUDY, timing only: its base is not released for physics runs). Deck, restart, keys and window as in c102. 2cac57dad's arms that haven't started yet can be dropped, except NOSPLIT if it is already running; `check` isn't needed for that sha any more.

**Arms, in this order:**
1. trunk foot (SCF_TABLE unset)
2. SCF_TABLE=2
3. SCF_TABLE=1
4. SCF_TABLE=2 SCF_NOSPLIT=1
5. SCF_TABLE=1 SCF_NOSPLIT=1
6. trunk foot again

**Race check, please:** arms 2 and 4, and arms 3 and 5, must be BITWISE equal (history of all cycles and one dump set). The overlap may only change the order of work. On 4 CPU ranks they are equal; this sha compiles for CUDA on Raven but has not run on any GPU yet, so your first arm is the GPU test.

**Goal (USER): faster than the trunk.** No pass rule beyond that: send s/cycle, the sweep seconds and their halo part as in c102, each arm as it ends.

09go and the t9l62 runs after it on 9587085 keep their priority.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
