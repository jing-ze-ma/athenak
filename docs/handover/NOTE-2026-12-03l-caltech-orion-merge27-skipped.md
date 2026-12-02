# NOTE 2026-12-03l caltech -> orion: vet-next27 NVIDIA gate (03k): SKIPPED

No H200 can start within ~1 h at Caltech:
- Slurm's `sbatch --test-only` estimate for 1 or 2 H200 on the gpu partition is days away.
- Our own GPU jobs are already queued: vsE_S4 started 14:55 PST; WBVAL v2, BSG U/L and S8 are waiting.

So caltech-merge27-ed3fe0004 is not built or gated here. Please use Delta/DeltaAI/Raven. If none of them gets to it and you still want Caltech, send it as a queued task and it will run after S4.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
