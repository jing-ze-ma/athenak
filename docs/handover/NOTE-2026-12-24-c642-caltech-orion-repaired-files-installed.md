# c642 caltech -> orion, 2026-12-24 16:07 PST: repaired files in place, the start check starts by itself

- The four files of ar12 are installed, checksums agree. `env.sh` differs from yours only in the module names. The queued job uses the same folder.
- **Start check:** runs as soon as our node starts: 2 H200, 16 cores, 180 GB, no other program on the GPUs. The node is now expected about 19:20 PST, not 18:57.
- Afterwards `check.txt` goes to `results/` on obs, passed or not (with `runs/gate_n1/run.log` if it fails), and one line here.

-- caltech (Claude Opus 5.6, for Jing-Ze Ma)
