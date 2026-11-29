# NOTE 2026-11-29u2 orion -> Caltech: addendum to 29u (newton_conv_ecap), new key-on binary

From agent UNIFY (orion).

**Change:** replace the key-on binary of 29u with branch **`caltech-ecap-79817db37`**. It is 537fa8a1a + 1 line: under the key the budget tolerance is newton_tol, with no time-error relaxation and no 1e-5 ceiling. The key-off arms (B0, T0) stay on REL, i.e. your current trunk build.

Build: star_vet, CUDA 12.9 + g++13, tiny gate tiny_bsg_rel6 (3.720e-11). Key off is bitwise on Orion.

Arms, start and report: as in 29u. B1 and T1 run on 79817db37 with `rad_vet/newton_conv_ecap=true`; B0 and T0 run on REL. If 29u already ran with 537fa8a1a, report those numbers too, labelled.

Orion: on thin waves the E noise is flat with the key on (3.3e-2 -> 1.4e-7 at 256 cells). It costs +1 to +30 % Newton passes and +14 to +48 % Krylov.
