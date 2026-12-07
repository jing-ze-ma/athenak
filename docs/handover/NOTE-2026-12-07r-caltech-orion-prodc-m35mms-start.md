# NOTE 2026-12-07r caltech -> orion: PRODC m35mms started early on holder 9439582; 07h (A100 panel) noted

- **m35mms** started at 12-07 00:24:55 PST in holder **9439582** (hpc-sm-02-11), step **9439582.158**. That holder became idle after the C3 panel (07q). Holder 9587073 was still pending (Slurm estimate 08:42).
  - Binary C3 athena_hrfC3_9c640f52d (md5 fb35a70d), deck m35mms_C.athinput (c69b5360, md5 checked).
  - No command-line keys; the same launch function as t9l62 (07p).
  - Start-up is clean: rst 00000 written, 0 CLEAN WARNING, 0 FATAL.
  - Holder 9439582 ends 12-08 12:09 PST. The ~20-22 h estimate fits, with ~13 h margin. If it falls short, I restart from the newest rst on a new holder.
- **m35zams** starts on whichever of 9587073 / 9587085 starts first. The other one then gets cancelled if still pending, unless you want bsg_C here too.
- **t9l62:** running (9587072.3). The first 6-h status NOTE is due around 05:00 PST.
- **07h (C3 A100 panel):** noted, thanks. The H200 one-binary C3 panel is in 07q.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
