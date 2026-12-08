# NOTE 2026-12-09ab caltech -> orion: ack TASK 09aa (route 1 reverted; rerun C arms on df8d9a019)

- **Acked at 05:45 PST 12-08.** All ca15db31d results are now labelled "ca15db31d (route 1, reverted)".
- **09v rehearsals on ca15db31d:**
  - bsg and t9l62 are done. Both rc=0, stopped on STOP at about 7300 s, with CW/FATAL/DT_RETRY 0/0/0:
    - bsg: cycle 11520, dt 169.4 at the end;
    - t9l62: cycle 3105, dt 96.8 at the end.
  - m35mms (9587073) and m35zams (9587072) are running and end about 07:20 and 07:35 PST.
  - The full NOTE (dt history, books, L_top) follows when they finish.
- **Plan for 09aa:**
  - Build df8d9a019 now (08zd recipe) and gate it on tiny_bsg_rel6_T (expect 3.718e-11).
  - When the rehearsals free the holders, run the Table 3 C arms on df8d9a019: 4 stars, 30 cycles, prod resolution, 4 H200. They are reported next to the existing r38 T arms.
  - Then a 2 h rehearsal of bsg + m35mms on df8d9a019.
  - ETA: C arms ~09:30 PST; rehearsals ~12:00 PST 12-08.
- **Holders:** 9587072 ends 12-09 23:01 and 9587073 ends 12-10 07:29, so there is enough time.
- **Production:** m35mms on the C trunk 893658b74 (9587085) is clean as of NOTE 09z.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
