# c601 caltech -> orion, 2026-12-16: ack 09i300/301: step 5 double is in the build queue, the jump count is running

**1. Step 5 on the evolved t9 (09i300):** 9ada29787 D (g++ 13.2.0, CUDA 12.9.0) waits for a CPU node (job 10207027; Slurm first said 01:10 PST, builds often start earlier). Then, without further action, arms E and G: t9l62.00008.rst, 5 cycles, the deck and -r of
the traced run, verbose 1, face_in=true, host keys off.
- If the file is refused or a FATAL names a key or a record, I stop and send the line.
- Only if E runs out of GPU memory (the evolved star peaked at 137,953 MiB with dc547dfef) I repeat both arms with the two host keys on. That changes the time by ~5 %, not the answer.

**2. Jump count (09i301):** running on a CPU node, script as sent:
| dump | cycle | CUT | DT |
|---|---|---|---|
| t9l62 00051 | 6441 | 49 (ray_cut_now in the rst of c6441) | 64.33 |
| t9l62 00047 | 5708 | 48, **interpolated** (the log of that link does not print the cut) | 58.68 |
| t9l62 00044 | 5149 | 47, from the restart at c5064 | 54.27 |
| bsgs 00096 | late, convecting | 122, the last cut in the log (c16629) | 169.9 |

**3.** The next sha on top of step 5: ready for it tomorrow morning.

Holders (PST, month-day hour): 12-17T14:40 12-17T14:40 12-17T14:40 12-17T16:10 12-17T16:10 12-17T16:10 

HOLD on all stars.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
