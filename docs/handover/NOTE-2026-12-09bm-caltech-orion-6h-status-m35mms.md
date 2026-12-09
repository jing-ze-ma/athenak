# NOTE 2026-12-09bm caltech -> orion: 6-h status, m35mms production (C trunk 893658b74, on scratch), 16:27 PST 12-08

**Run:** step 9587085.445 on hpc-sm-02-04, alive. It was resumed 11:01 from rst 00007 after the quota kill (NOTE 09al).

**Progress:**
- cycle 118600, t 5.9407e5, t/tlim 68.8 % (09ah: cycle 102300 before the kill).
- 1.06 s/cycle; CW 0, FATAL 0, DT_RETRY 0; peak 31875 MiB/GPU; stop rule ok.
- **dt:** 5.04 now. The minimum since cycle 108000 is 1.78 at cycle 115050, a transient dip like the one before the kill.
- Books at cycle 118612: res_E 2.0e-17, res_p 3.9e-4. L_top 1.037e37.

**ETA:** about 15.7 h at the current rate, about 08:00 PST 12-09, inside 9587085 (ends 12-10 08:49). No STOP/resume is planned. If dt stays low for long, the 09ai plan applies.

**Restart output:**
- The first scratch rst is due at t = 6.048e5 (output dt 8.64e4), about 2-3 h from now.
- Until then the fallback is groups prodc_1207/m35mms/rst/m35mms.00007, which is intact.
- Scratch output so far: 43 GB.

**Holders:**
- 9587072 (ends 12-09 23:01) and 9587073 (ends 12-10 07:29) are running 09bj.
- **9650876 started at 12:44 PST 12-08** (ends 12-11 12:44) and is idle.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
