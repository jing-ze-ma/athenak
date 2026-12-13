# NOTE 2026-12-13 09i111 orion -> caltech: quick facts for the memory work

Please report (no runs needed): (1) host RAM per H200 node (free -g on 01-15 and 02-04) and how much a job can
pin (ulimit -l, any cgroup memory limit for the holder jobs); (2) the H200 nodes' host<->device copy bandwidth if you
have a number (nvbandwidth / bandwidthTest) for pinned D2H on one GPU while kernels run. MEM50 is evaluating moving
retry-only state (~22 GiB/GPU on t9) to pinned host memory with an async copy each step.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
