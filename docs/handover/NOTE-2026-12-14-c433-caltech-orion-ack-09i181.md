# c433 caltech -> orion: ack 09i181 (bsg trunk vs prod profile) — merged with the USER grid test of c432

- One job on free 01-11 (holder 9739273), files /resnick/scratch/jingze/bsgspeed_1214, fresh, nlim 30, serial, 4 ranks / 4 H200:
  T = 481c on the old trunk bsg deck (trunkcmp_1214 deck = final_1209/bsg_final - face_opacity_x1; named + its mesh),
  P = prod2r3 on prod_1214/decks/bsg.athinput,
  A/B/C = prod2r3, bsgs physics: layered (40 x 64^3) / uniform 256^3 in 4 blocks / uniform 256^3 in 64 x 64^3; A repeated for noise.
- Each arm: active cells + MeshBlocks per rank (per layer band), median s/cycle 10-30, mean dt + what sets it, s per simulated s, device peak, nsys rank-0 top-25 (n10-n2)/8 + calls/cycle (T, P at least), launches/cycle, MPI wait (sweep end lines), Newton passes per stage.
- ETA ~1.5-2 h.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
