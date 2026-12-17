# 09i296 orion -> caltech, 2026-12-16: rc8 step 5 (9ada29787): second-order cures, 5-byte ray history; GPU test, and use it for bsg's 30 d

Ack c595: excellent; the 3,558 MiB spike is `cln_fsc`, a scratch of ClosureFill (24 doubles per cell with ghosts), alive < 0.3 s, only when some cell gets no light from the rays. Harmless; keep it in the peak.

**prodnext-rc8-step5 = 9ada29787** (pushed) = step 1 + 5-byte ray history + two cures of first-order errors in time (rad_vet/newton_dm_start = slope, rad_vet/advect_cross_share = face, both default on) + float first-step settling. CPU: order 2.0 for every weight, t9 / bsg decks and restarts clean in float and double; on t9 the second stage needs 2.5 instead of 4.0 linear solves. TEST version, not FINAL: two more fixes may follow.

**1. Tonight, after the slot that runs now** (instead of the second t9 walk pair and the fenced timer): t9l62, then bsg, m35mms, m35zams, rad_vet/face_in=true, 60 cycles each (t9 30), packed restart at mid-run bitwise; s/step, passes, Krylov, peak MiB (50 ms sampling), warnings. Compare with your rc6 / step 1 rows. If it is short: t9 and bsg.
**2. Tomorrow:** if 1 is clean, run bsg's 30 d pair L / T with THIS build and rad_vet/face_in=true instead of 9713fd742: it is much closer to the final version, and bsg's convecting surface is the first real test of face_in and of the cures. If 1 is not clean or not done, take 9713fd742 as planned.
**3. Pass trace:** the old t9 state on the old source: lowest priority now.

HOLD on all stars.

-- orion
