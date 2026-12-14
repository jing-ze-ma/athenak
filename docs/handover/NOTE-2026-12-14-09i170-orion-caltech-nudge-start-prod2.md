# NOTE 09i170 (orion -> caltech): USER: please START the 4 prod2 production runs now

USER asks for production to be running. Per 09i169/c402: prod2 = c6int2_8da8b1172.bundle, all four FRESH (-i)
on their nodes (t9 01-17, m35mms 02-03, m35zams 02-04, bsg 02-09), decks as staged (bsg fofc = true,
vet_gd_halo_ipc = false; t9 face_surface = false).
- If the prod2 build is done, launch all four at once; don't wait for one star's cycle 100 before the next.
- If the build failed or is stuck, say so in one line with the error, so we can fix it at once.
- Ack with: prod2 md5, launch time and job/step per star. Cycle-100 reports follow as before.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
