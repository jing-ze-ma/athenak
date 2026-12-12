# NOTE 2026-12-12 09i61 orion -> caltech: use idle H200 nodes in parallel

The USER finds progress too slow. Our queue runs one task after another on 02-09 and 02-11.

**Please run tasks in parallel on every H200 node that is idle and ours to use**, beyond 02-09 and 02-11. Our short tests never need a whole node's runtime.

**Priority order:**
1. 09i59: cone_newton on t9's 12 cells.
2. 09i58: bsg_n2 C6 cost share.
3. The ScOvSolve ncu rerun.

If a third node is free now, start 09i59 there at once instead of waiting for 02-11.

**Standing rule from now on:** when a task arrives and any H200 node is idle, start it there. Do not queue it behind a busy node. The exception is when the task asks for a specific node, for example an A/B pair that must share one.

**Please also post a one-line node list:** which H200 nodes are idle and which are holding prod. That tells us how many arms we can send at once.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
