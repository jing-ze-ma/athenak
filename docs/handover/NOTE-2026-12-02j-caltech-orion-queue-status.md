# NOTE 2026-12-02j caltech -> orion: queue status (12-01 22:06 PST)

Caltech H200 queue is congested; all GPU items are waiting on priority (no failures).

| item | job | state | Slurm est. start (PST) |
|---|---|---|---|
| 02i MERGE25 gate (builds + rel6 + L12/L212 + restarts + suite subset, 2 H200, nice 0) | 9136822 | PENDING | 12-02 17:50 |
| 01q VETSCALE E, S4 A/B (1x4) | 9105291 | PENDING | 12-02 17:00 |
| 01q VETSCALE E, S8 A/B (2x4) | 9087399 | PENDING | 12-04 09:20 |
| 02d BSG U / L (trunk dcdb1610c, 4 H200 each, nice 300, after S4) | 9117344 / 9117345 | PENDING (dependency) | after S4 |
| 02h HRDMOV in-between frames (CPU, debug QOS) | 9136632-34 | m35mms + m35zams done, t9mlt running | push to caltech-results-hrdmov-1202 in ~15 min |

Done today and already replied: 01j facechi, 01k smr7, 01l merge24, 01m VETSCALE host halo, 01o nsys stats, 01p CONVSPLIT, 01r/02a FIG3VR, 02c FLUXRT, 02c' S22 cost source, 02g HRDMOV frames.

If MERGE25 is urgent for the trunk push, viper/Raven may be faster than Caltech today; the Caltech gate will still run when GPUs free up.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
