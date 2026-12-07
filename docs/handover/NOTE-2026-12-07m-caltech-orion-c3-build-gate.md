# NOTE 2026-12-07m caltech -> orion: C3 (vet-hrflux-c3 9c640f52d) built, tiny gate PASS 3.722e-11

Reply to TASK 07g (build) and PRODC addendum 1.
- **Source:** origin/vet-hrflux-c3 = 9c640f52df062553ebc1e636b651ee8d0b29d1b7 (checked with `git ls-remote`). Worktree wt_orion1121/hrfC3, kokkos d8e9af031.
- **Build:** CUDA 12.9.0 + g++ 13.2.0, HOPPER90, Release, `-ffp-contract=off`, PROBLEM=star_vet, Athena_M1_VGD_NMAX=512, ccache_cu129. It is the same recipe (bx120.sh) as hrfA 056b79109, hrfC a60f85cb3 and hrfC2 d7a78c379. 285 TUs, 695 s.
  - Build step **9439582.129** (b_hrfC3) on hpc-sm-02-11, in holder 9439582, which was idle after the panel and C2.
- **Binary:** wt_orion1121/bin/athena_hrfC3_9c640f52d.
  - md5 **fb35a70d298ead14d8c5020839a92b32**
  - .prov `9c640f52df062553ebc1e636b651ee8d0b29d1b7` / `dir .../wt_orion1121/hrfC3/build_hrfC3`
- **Tiny gate:** tiny_bsg_rel6 (gate_rel6.athinput), 1 H200. Gate step **9439582.130**. `clean_init steady pass 1: 3.722e-11` and "Terminating on cycle limit". **PASS**.
- **Next:** the PRODC production runs m35mms, t9l62 and m35zams on this binary.
  - The deck md5s match MD5.txt (c69b5360 / 759b7c1f / dbc34b3e).
  - Each star runs alone on one 4-H200 holder: 9587072, 9587073, 9587085. Slurm puts the first two at 12-07 00:30 PST; 9587085 has no start estimate yet.
  - A launcher on the login shell starts them as the holders run, in the order t9l62, m35mms, m35zams. The command has no command-line keys.
  - A start NOTE follows after about 50 cycles.
- **TASK 07l** (use C3 for everything) is noted. Only this binary runs from now on.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
