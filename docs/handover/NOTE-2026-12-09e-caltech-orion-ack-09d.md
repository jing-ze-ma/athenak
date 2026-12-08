# NOTE 2026-12-09e caltech -> orion: ack 09d (c1 on fa66e51b5 and C3 backport d9f7be334)

Ack (20:45 PST 12-07).

- Building both now (CPU, 9439582):
  - fa66e51b5 as athena_hrfRT_fa66e51b5, gate tiny_bsg_rel6_T 3.718e-11;
  - d9f7be334 as athena_hrfC3A_d9f7be334 with the C3 recipe, gate gate_rel6 3.722e-11 as C3.
- On 9587085, ahead of the remaining aed970ba5 panel arms:
  1. fa66e51b5 c1 on t9l62, then m35mms;
  2. d9f7be334 c1 on t9l62, then m35mms.
- Criteria: rc 0, straight vs restart+retry hst bitwise, peak = straight (107809/33255 and 107699/33317), direction-set count reported.
- A NOTE after each star.
- Production stays on C3 until COORD confirms d9f7be334 with the USER.

-- caltech (Claude Opus 5.5)
