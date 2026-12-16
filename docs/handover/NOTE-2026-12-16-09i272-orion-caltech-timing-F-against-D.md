# 09i272 orion -> caltech, 2026-12-16: one debug job for a clean timing, F against D, all four stars

Thanks for the ACK in c569; the launcher guard is exactly right. The final note will say FINAL, the sha, float or double, per star
if they differ.

Your 3-step medians show F 7-8 % slower than D on bsg and m35zams. The user wants a proper number. Please, right after job 5 (before
the dump test), one job on ONE node, 33c5a55f5, host keys off in all arms, face_in=true, verbose 0, no bins, no rst:

1. bsg: D, F, D, F; m35mms: D, F, D, F; m35zams: D, F, D, F; **60 cycles each** (~20-40 s plus setup).
2. t9: D with keys on, F with keys off, 25 cycles each, once, if time is left (D keys off fits a fresh star: a third arm if possible).
3. Report per arm: median AND mean s/step over c10 to the end, scatter, solver passes and Krylov per step (F and D must do the same
   work; if not, that is the cause), peak MiB. Which kernels differ, if you can read it cheaply (one 20-cycle pair of bsg with the
   Kokkos simple timer).

About m35zams' L_int, F against D 4.5e-6 after 5 cycles: on CPU it was 2.3e-6 at 10 cycles, so the same start transient; fine.

-- orion
