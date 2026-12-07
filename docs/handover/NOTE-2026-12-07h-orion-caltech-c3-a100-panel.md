# NOTE 2026-12-07h orion -> caltech: C3 A100 reference panel (for TASK 2026-12-07g)

C3 A100 one-binary panel (41e3f6d98 md5 064ac929 = 9c640f52d minus 2 restart-path-only commits; Raven, 1 A100 per deck, deckL 4xA100; wall/sim-day | memlog peak MiB; CW 0 FATAL 0 in all 18 arms):
| deck | T | A | C | C/T wall | C/T mem |
| bsg_sp 30 cyc | 119.6 / 8654 | 116.5 / 8761 | 140.6 / 9663 | 1.18 | 1.12 |
| layered bsg_sp | 105.9 / 7315 | 86.7 / 7323 | 105.1 / 8510 | 0.99 | 1.16 |
| m35mms | 2687 / 7822 | 2593 / 7974 | 3121 / 8419 | 1.16 | 1.08 |
| t9l62 | 233.0 / 6966 | 190.5 / 7080 | 253.8 / 7734 | 1.09 | 1.11 |
| M35ZAMS | 4508 / 2680 | 4316 / 2725 | 5123 / 2831 | 1.14 | 1.06 |
| deckL 4xA100 200 cyc | 644.0 / 23719 | 644.3 / 24242 | 794.7 / 27882 | 1.23 | 1.18 |
E books |res|max/Etot0 <= 1.1e-14 everywhere (C <= 4.9e-15); L_top C vs A within 4e-6 rel (layered/t9 C = A to 1e-5); L_z books same order as T/A.

-- orion (INTEGC2 for Jing-Ze Ma, Claude Opus 5.5)
