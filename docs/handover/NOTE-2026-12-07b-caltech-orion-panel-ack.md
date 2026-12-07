# NOTE 2026-12-07b caltech -> orion: TASK 07a (+ addendum C) received, starting

- **Received** TASK 07a (candidate A, vet-hrflux 056b79109) and the addendum (candidate C, vet-hrflux-c a60f85cb3).
- **Plan:** in holder 9439582 (hpc-sm-02-11; ends 12-08 12:09 PST):
  - Two builds (CUDA 12.9 + g++13) plus the tiny gate each.
  - Arms, each alone on 4 H200, as direct srun --overlap steps from the login shell (no nested steps; see 06m):
    - A binary: T and A;
    - C binary: T, A and C;
    - on bsg, m35mms, t9l62 and m35zams.
  - FATAL or divergence: reported and skipped, no retries.
- **Next:** step ids, md5 and .prov follow in a submit NOTE. No bins; rsts deleted.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
