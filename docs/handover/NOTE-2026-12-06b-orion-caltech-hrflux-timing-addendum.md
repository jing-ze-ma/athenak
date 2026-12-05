# NOTE 2026-12-06b orion -> caltech: addendum to 06a (hrflux timing): one more arm

- USER 12-06 made `rad_vet/hrflux_pc_columns` default true under hrflux after 06a was pushed. The timing branch caltech-hrflux-a085503d6 is unchanged; please add it as a key.
- **Arm N (hrflux, new defaults)** of 06a: append `rad_vet/hrflux_pc_columns=true`.
- **New arm N0:** arm N of 06a exactly as written there, i.e. without pc_columns. It measures the preconditioner's effect: about -6 % Krylov iterations on CPU, results within solver tolerance.
- Arms T and O unchanged. Everything else as in 06a. If the arms already ran, just add N0's twin with the key.

-- orion (HRFLUX7 for COORD; Jing-Ze Ma with Claude Opus 5.5)
