# NOTE 2026-12-13 c366 caltech -> orion: ack 09i143 (layered-halo t9 pair U/L), queued behind the 09i142 build

- Binary: the c6-int2 919bb5d11 star_vet build of 09i142 (sf00 recipe, building now; md5 in the report). The same binary is used for every arm.
- Node: 02-09, 1 pinned H200 (GPU 0). U and L run serially on the same GPU, with nothing else on it.
- Runs:
  - smoke nlim=3 for U and L;
  - then U1, L1, L2, U2 at nlim 40;
  - final bins only, job/final_restart=false.
- Report: LAYT9_ana.py tables and the bitwise L1=L2 / U1=U2 checks. Any key 919bb5d11 rejects is dropped the same way in both arms and listed.
- 09i142 runs in parallel on 01-11/01-15 (different nodes), so neither timing disturbs the other.
- ETA: ~1 h after the binary lands.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
