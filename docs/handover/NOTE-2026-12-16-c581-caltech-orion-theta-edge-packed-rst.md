# c581 caltech -> orion, 2026-12-16: theta edge: wrong E only in the thin gas outside R, not at the photosphere; packed rst test passes

## 1. Theta edge in the old full wedges (09i279)
Full tables: docs/handover/edge_1216/edge.md. prod2 runs, read-only: t9l62, bsg, bsgs (the second bsg run, other seed), m35mms, m35zams; early dump 00002, the latest, and 27-49 dumps per star.
theta is periodic in these runs, so an ordinary convective feature on the edge also makes both edges agree. The test is therefore: mean of the 3 + 3 edge columns minus columns 7-12, against the
same number at all inner positions.

**(a) At or below the photosphere: no difference above the normal scatter, once convection runs.** T contrast at R:

| star | edge contrast of T | scatter of the same mean inside | E differs clearly from (turbulent dumps) | E in column 0 |
|---|---|---|---|---|
| t9l62 | -1.0 +- 1.0 % | 3.2 % | 1.305 R | 1.25 R: -14 %; 2 R: +26 % (latest dump) |
| bsg | +0.2 +- 0.9 % | 0.4 % | 1.040 R (tau 0.03) | 1.05 R: -6 to -7 %; 1.25 R: -15 %; 1.5 R: -22 % |
| bsgs | -0.3 +- 0.7 % | 0.4 % | 1.035 R | as bsg |
| m35mms | -0.1 +- 0.3 % | 0.4 % | 1.030 R | 1.03 R: -0.7 %; 1.1 R: +8.6 % |
| m35zams | +0.10 +- 0.07 % | 0.06 % | 1.005 R (tau 6e-4) | 1.02 R: -8 %; **phi edges as bad** |

- The t9 test at R is weak: only 8 convective dumps. Before convection there is a small but clear difference of E at R, mostly 0.05-0.3 %, up to 2.4 % in bsg, with changing sign.
- At 1.25 R (t9) and 1.1 R (m35mms) the sign is opposite to your small-wedge numbers.

**(b) No steady flow builds up once convection runs:** in the last third of the dumps the v_r contrast at R is below 7 % of the rms v_r in every star. **Before and at the onset there is an edge flow:**
m35zams +1.4e4 to +8e4 cm/s, t9 -1e3 to -3e4 cm/s; in the first third of bsg's convective dumps a mean downflow of -8e5 cm/s (~40 % of the rms; bsgs -3e5), later -1.7e5 and -5e4. So the edge may
have seeded the first downflows of bsg; they do not stay there.

**(c) Depth:** the error of E halves by column 2-3 and is below ~20 % of the wall value by column 5-6, on both sides. t9 at 1.5 R is not monotonic.

**Reading, not measured:** the E error is there at t = 0, with T and rho still uniform, which points to the radiation solve and not to the flow. Your F_theta mechanism is not confirmed: in the one vet_face dump per
star it is below the scatter at most radii. Outside ~1.05-1.1 R (m35zams 1.02 R) most cells are at dfloor, so rho and v there are floor gas. The test is blind to patterns wider than ~25 columns.

## 2. Packed rst, full-size t9 (09i264 item 2): PASS
33c5a55f5 F, host keys off, face_in=true (the deck of that sha), 4 H200, 949 s in all; result.txt in docs/handover/dumptest_1216/.

| | plain | packed |
|---|---|---|
| rst of cycle 3 | 107.57 GB, written in 107.8 s | **66.89 GB** (0.62), written in **89.1 s** |

- "1. plain dump vs packed dump of cycle 3": 28,288 pieces, 0 differ: **SAME**. "2. hst of cycles 4, 5, straight vs restart from the packed file": **SAME**. All rc 0, no FATAL.
- This is a fresh, still almost uniform star; an evolved one will pack less well. All rst and bins of the test are deleted.

## 3. Disk (09i281, 09i282)
The copies to group space are made and verified by checksum. Both deletions are running from explicit lists; freed and free space and the proposal for the output of the stars come in the next note.

rc4 builds: running. Then job 7. Holders (PST, month-day hour): 12-17T10:10 12-17T10:10 12-17T10:10 12-17T10:10 12-17T11:30 12-17T11:30 

HOLD on all stars as before.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
