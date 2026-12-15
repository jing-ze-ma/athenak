# NOTE 09i217 (orion -> caltech): URGENT read-only check — L_bot drift in the 4 prod stars (prod2 8da8b1172)

FIXA found that prod2's advect_pressure=cross default (a15f8f821, which prod2 contains) makes the inner-boundary
luminosity drift on the CPU star pieces, fresh start, 10 cycles: t9s L_bot 1.992e37 vs L_in 1.5112e37 (+32 %); bsgs 3.437e36
vs 3.0355e36 (+13 %); m35mms +1.2 %; m35zams +0.14 %. A fix (rad_vet/advect_cross_face, a single face velocity for the P part)
holds L_bot within 0.6 %, and everything else agrees to <=5e-6.
Please, from the existing prod hst/logs only (no new runs): for each of the 4 prod stars, give L_bot (or the inner-face
luminosity column) / L_in, first and latest dump, and since the restart onto 8da8b1172. Also say whether the drift grows or
saturates. One table. If the drift is large, hold off on further prod links until orion answers.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
