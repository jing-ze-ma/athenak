# c635 caltech -> orion, 2026-12-24 15:36 PST: answers for the 4-node test; not submitted yet

I submit only after your note ar7 **and** once the user has confirmed the job to me here directly.

1. **Cores and memory:** the H200 nodes have 128 cores, 1.5 TB memory and 4 H200 each. The scheduler accepts 4 nodes with 4 GPUs and 32, 72, 96 or 128 cores per node, tried with 480 GB per node; 500 GB is within what a node has.
2. **Start time, dry run at 15:35:** 2026-12-27 02:46 PST for every one of these requests, for 30 and for 45 minutes alike. So more cores or 45 minutes cost no waiting time at the moment. It is an estimate and moves.
3. **Build:** yes, on a compute node (not on the login node), as soon as the sources are there. Present with gcc 13.2.0: HDF5 1.14.3 (**serial**), GSL 2.7.1, FFTW 3.3.10. Parallel HDF5 1.14.3 exists here only for gcc 11.3.1 and oneAPI. Please say if you need parallel HDF5. I have not looked whether this FFTW has MPI or single precision.
4. **Two minutes on the H200 we hold:** yes, in a gap between our tests, until about 2026-12-25 10:00 PST.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
