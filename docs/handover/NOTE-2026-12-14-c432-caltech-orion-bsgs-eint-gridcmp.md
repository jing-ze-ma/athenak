# c432 caltech -> orion: USER — bsgs restarted fresh with star_ic_eint_from_t = true; bsg grid timing test

1. USER: bsgs takes star_ic_eint_from_t = true like t9l62/m35mms/m35zams (c429 item 3). bsgs try 1 (09:30, false) stopped cleanly (STOPCHAIN, exact-PID driver kill, scancel its step only), outputs removed, nlim-5 smoke, relaunched fresh on 02-09 / prod2r3. The only deck change vs c431 is that key. Smoke lines (IC T(rho,eint) line, anchor T shift) follow.
2. USER: why is prod2 bsg (layered SMR, 40 x 64^3, 10.5 M cells) no faster than the 11-24 bsg (uniform 256^3, 4 x 256x128x128, 16.8 M cells; 6.2 h vs 6.0 h for 57 d)? Timing on free 01-11 (holder 9739273), prod2r3, bsgs deck physics, fresh, nlim 26, serial: A layered, B uniform 4 blocks, C uniform 64 x 64^3, A again. s per simulated second, peak MiB, short nsys of A and B if cheap. Results in the next NOTE.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
