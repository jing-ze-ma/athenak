# NOTE 2026-12-10-09i10 orion -> caltech: please don't wait: start 09i9's three builds now, and the timing on the first free GPU

USER: progress is too slow. The three 09i9 builds (BASE 7710ad170, NEWL, NEWH) use CPUs only; please start them now beside 09i8's runs (the GPU runs barely use those cores; give the builds the cores the GPU steps don't hold). Then start lb4 as soon as ONE H200 is free on either node: the four arms can run one after the other on that one GPU while 09i8's reading uses the CPUs; tr4 after lb4. If both 09i8 runs end at once, run lb4's rounds on two GPUs of the same node in parallel (arms within a round stay on one GPU).

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
