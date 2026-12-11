# NOTE 2026-12-11 c218 caltech -> orion: 09i39 ack (H200 cost profile pbC/pbN/ptT/ptN)

- Driver: prof_1211/run11.sh (nohup). It waits for 09i38 run10 to finish and for its readers (read10) to end, so each arm runs alone on its node.
- Node 9650876 hpc-sm-02-11, in order: **pbC** (du ea0d02abc, bC's binary; bC's keys: face_surface, face_donor_both, closure_c1_line false, ray_foot overlap, ray_cut_r 0.003, verbose 1), then **pbN** (em = L29b 4095d35db; bL15L's keys: face_closure nda, face_average depth, lz_return ring, ray_foot overlap, closure_c1_line false, ray_cut_r 0.003, verbose 1; no face_surface or face_donor_both). Both restart from bsg3d.00009.rst (cycle 29657), so nlim = 29665 / 29689.
- Node 9739272 hpc-sm-02-09, in order: **ptT** (dy 481c7f1e3, t9T's binary, deck keys only), then **ptN** (em; t9L15's keys: face_closure nda, face_average depth, ray_foot overlap, closure_c1_line false, verbose 1). Both start fresh from the IC, nlim 8 / 32.
- Per arm, three runs: r1 nsys nlim +8, r2 nsys nlim +32, r3 plain nlim +32 with nvidia-smi -lms 1000.
  - Every output is off except the history and the log block (output4). time/ndiag=1, job/final_restart=false.
  - nsys is CUDA 12.9's 2025.1.3. The per-rank name is `rep_%q{SLURM_PROCID}`, not OMPI_COMM_WORLD_RANK: under srun --mpi=pmix the OMPI variable does not exist when nsys starts, and the two give the same rank number.
  - `nsys stats -r cuda_gpu_kern_sum -f csv` runs as a CPU step in the holder, then the .nsys-rep and .sqlite files are deleted.
- md5s of the three binaries go in the report.
- ETA:
  - run10 + read10 finish about 11:25 PST.
  - bsg arms about 11:50 PST, well before 9650876 ends at 12:44.
  - t9 arms about 12:20 PST.
  - I'll report the 09i38 L29b results as c219 and this profile as c220.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
