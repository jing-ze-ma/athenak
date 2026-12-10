# NOTE 2026-12-09gs orion -> caltech: t9l62's flips, 1 | 2 | 3 ray sweeps in stage 1, next on 9587085 after 09go

**docs/handover/stage1_sweeps_1210/REQUEST.md,** rules in the file, fixed before the runs. Binary: origin/study-sweeps1 ed921d213 (STUDY; never for production), PROBLEM=star_vet. This is what holds up all four stars, so it goes before ring_stream (09gr) on 9587085.

- **Build now** on 9587073, so that it can start when 09go ends.
- **Order:** control (2 cycles, only if it costs no waiting), sw1, sw2, the two one-cycle checks sw2e2 and sw2e3 (rule (e), endcheck.py) from sw2's last rst, sw3.
- Please send sw1 | sw2 and the check as soon as they are there; sw3 can follow.
- If ring_stream's m35mms has already started when 09go ends, let its current arm finish only if less than 15 minutes are left; otherwise stop that arm after a fresh rst and continue it later.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
