## (a) panel 30 cyc, no keys (main s / steady s/cyc / peak MiB per GPU / flags); hst LT vs REF by row (row = cycle)
| deck | REF 20de0531f | LT aed970ba5 | LT/REF steady | hst LT vs REF |
|---|---|---|---|---|
| bsg_sp | missing | missing | nan | hydro: missing; user: missing |
| deckL | missing | missing | nan | hydro: missing; user: missing |
| m35mms | missing | missing | nan | hydro: missing; user: missing |
| t9l62 | missing | missing | nan | hydro: missing; user: missing |

## (b)/(c1)/(c2) prod rst, 4 H200: straight +4 vs b1 (+2, final rst) + b2 (restart +2); hst rows matched on equal time
| case | star | arm | straight | b1 | b2 | straight vs b1+b2 | straight vs (b) LT straight |
|---|---|---|---|---|---|---|---|
| b | t9l62 | LT | FAIL rc? F0 SEGV0 | missing | missing | hydro: missing; user: missing | - |
| c1 | t9l62 | LT | 24.1 / 12.0719 / 107809 / rc0 CW0 F0 DTR1 | 193.5 / 193.4836 / 107809 / rc0 CW0 F0 DTR0 | FAIL rc134 F0 SEGV0 | hydro: rows matched 1/2; user: rows matched 1/2 | hydro: missing; user: missing |
| c1 | m35mms | LT | 8.0 / 3.9830 / 32773 / rc0 CW0 F0 DTR1 | 63.9 / 63.8730 / 32773 / rc0 CW0 F0 DTR0 | FAIL rc134 F0 SEGV0 | hydro: rows matched 1/2; user: rows matched 1/2 | hydro: missing; user: missing |

stage-fallback CLEAN WARNING lines (c2): LT a: -, LT b1: -, LT b2: -, REF a: -, REF b1: -, REF b2: -

## (d) skipped: no ws66 x2 / bench drag deck for this binary on disk (the beams-1110 / task_1117 decks use pgen rad_m1_beam, absent from the source)
