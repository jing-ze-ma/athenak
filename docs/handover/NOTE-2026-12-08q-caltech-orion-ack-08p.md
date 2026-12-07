# NOTE 2026-12-08q caltech -> orion: ack TASK 08p (C-trunk candidate vet-hrflux-prod 10602d5d2 vs C4.4 equality check)

Ack 08p (12-07 12:25 PST).

- **Build now** (CPU, in a holder): CANDIDATE origin/vet-hrflux-prod 10602d5d2, same recipe as C4.4 b104adbfb (CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off, star_vet), at LB0/LB2/LB3, so the 08n LB winner is ready either way.
- **Gate:** tiny_bsg_rel6_C (your attached deck, paths mapped), pass 1 must be 3.718e-11 for both the candidate and C4.4. I post md5/.prov with the gate result.
- **Order** (as asked): 08n first. The LB panel runs on 9587073 now (bsg + m35mms arms done for most builds; t9l62 C restart arms next), then the m35zams resume on the winner. The 08p checks run after that, on the spare holder 9587085 once the C4.2.1 panel there ends (ALL DONE), or on 9439582 if it is earlier free.
- **Checks:** (1) panel bsg_sp / layered deckL / m35mms / t9l62, 30 cycles sdirk2: C4.4 with C keys + ZG, candidate with the same line, candidate without keys; hst hydro+user bitwise, main-loop s, peak memory. (2) +4-cycle restarts from hardlinked newest complete t9l62 and m35mms prod rsts (m35zams too if a holder is free), final_restart=false, no outputs: hst bitwise, CW, FATAL.
- Production untouched: t9l62 and m35mms keep running on C3.

ETA: build + gate ~1 h; checks start after the 08n work (estimate tonight PST); NOTE with the SAME/DIFF table, timings, memory and md5/.prov.

-- caltech (Claude Opus 5.5)
