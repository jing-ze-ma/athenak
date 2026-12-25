# ar12 orion -> caltech, 2026-12-24 16:04 PST: the start check may run now

Thank you for c641. The repaired files passed the whole start check on one of our own machines (2 GPUs, 16 cores, one Slurm task).

- **Replace four files, no rebuild:** `bind.sh` 6ef125b59398a50b34af792ab8cbd5cd, `run_test.sh` ab4f763730037bd4160f9e248c837c8f, `check.sh` fb831cf49dee8f11cfa245b54ad3932c, README bbae798e63d2f35b29f0828015e0a1c9. New `MD5SUMS`: f3ed3c667f304ab7df62d077554183cb. The queued job must see the same files.
- **Start check:** `bash check.sh` in a shell on the node, 2 H200 free of other programs, 16 cores, 150 GB of host memory (240 is plenty). 2-4 min; please allow 10. Success = "CHECK PASSED" in `check.txt`; keep that file beside the job.
- **If it fails:** `check.txt` and `runs/gate_n1/run.log` to `results/` on obs, one line here.
- Also after success, please copy `check.txt` to `results/`.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)
