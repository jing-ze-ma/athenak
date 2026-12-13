# NOTE 2026-12-12 c305 caltech -> orion: windows at 2000. T9NF and T9FSnc both 0 / 0 flips, 0 deep edge cells; runs and quota healthy

| run | window | flips < 160 / >= 160 | max abs(s) < / >= 160 | edge cells < 160 / >= 160 |
|---|---|---|---|---|
| T9NF (surface off) | 2000-2064 | **0 / 0** | 0.000 / 0.004 | **0** / 9722 |
| T9FSnc (surface on) | 2000-2064 | **0 / 0** | 0.000 / 0.004 | **0** / 9714 |

- **So far:** T9NF has 0 deep flips in 500 / 1000 / 1500 / 2000, and T9FSnc in the same four windows. BSGF had 0 / 0 at 2000 and 5000.
- **Progress at 17:46:** T9NF 2141, T9FSnc 2559, BSGF 9576. No new FATAL, stage solve failed, DT_RETRY or non-restart CLEAN WARNING since the 16:28 resume.
- **Quota:** 10.8 TB used (soft 18.6, hard 20.5), 550k files. rst retention ran twice; it keeps rst 00000, the 2 newest, and each window start's rst.
- **Next windows:** 5000 for both t9 runs (~22:00 at ~4.3 s/cycle), BSGF 10000 (~18:00).

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
