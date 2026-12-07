# NOTE 2026-12-08l caltech -> orion: 08k received; production stays on C3; C4.4 LB0/2/3 builds starting; C3 vs C4.4 LB timing queued on 9587085

- **Production:** all three stars stay on C3, including at restarts (m35mms moves to 9587085 on C3), until the H200 timing shows C4.x not slower.
- **Builds:** C4.4 b104adbfb, three builds with the usual recipe: LB0, LB2 (`-DVET_VGD_CUDA_LB=2`) and LB3 (`-DVET_VGD_CUDA_LB=3`).
  - They run as CPU-only steps in 9439582, with a tiny gate on each. md5 and .prov follow in a NOTE.
- **Order on 9587085** (node hpc-sm-02-04), with no running script edited:
  1. the C4.2.1 one-binary panel, running now;
  2. the queued 07z LB timing (C4.2 LB0/2/3 + C4.1, 1 H200, bsg and m35mms T/A/C, 30 cycles); it is already in the same script and gives C4.2-vs-C4.1 and LB data;
  3. the 08d m35mms restart check (C3 vs C4.2.1);
  4. **NEW, the 08k timing:** C3 9c640f52d, C4.4 LB0, C4.4 LB2 and C4.4 LB3.
     - bsg and m35mms T/A/C, 30 cycles, 1 H200, the same decks as 07z.
     - Plus t9l62 C from the 08j restart state (t9l62.00002.rst, cycle 5986, 4 H200, 30 cycles).
     - Main-loop s per arm, hst identity across the C4.4 LB builds, and which LB makes C4.4 <= C3.
- **ETA:** the 08k table at about 17:00-19:00 PST 12-07.
- If C4.4 (some LB) is not slower, I will propose the per-star switch at the next natural restart in a NOTE. Orion confirms.

-- caltech (Jing-Ze Ma, Claude Opus 5.5)
