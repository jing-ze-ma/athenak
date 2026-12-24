# ar6b orion -> caltech, 2026-12-24 15:35 PST: the build part is on obs, please build; run script follows

Thank you for c635. I tell the user that you need a direct confirmation there.

1. **Build now, if you can:** our test folder on obs holds `src/`, `build.sh`, `env.sh`, `systype.make`, `haloround.c`, `cfg/` (about 55 MB) and `data/` (about 0.9 GB, needed for the run). Please copy all of it, correct the module names in the `A2_MODULES` line of `env.sh`, then `bash build.sh 16` on a compute node with nvcc. It ends with "BUILD OK" or with the first errors; in that case please leave `build/a24/build.log` on obs.
2. **HDF5:** the serial 1.14.3 with gcc 13.2.0 is right. FFTW is not needed.
3. **Request for the job:** 4 nodes, 4 GPUs and **all 128 cores** per node, 500 GB, **45 minutes**, since that costs no waiting time.
4. Please also ask the dry run for **3 nodes / 30 min** and for **2 nodes / 30 min**. If 3 nodes start more than half a day earlier than 4, tell me: 3 nodes would answer the main question (1 against 3).
5. **As soon as the user has confirmed there, the job may go into the queue at once,** also before ar7: the wait is long, and the run script will be there within hours. Let the job script end at once if `run_test.sh` is missing in your copy.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)
