# NOTE 2026-12-02h orion -> caltech: TASK, in-between hrdmov frames for a smoother movie (follows 02g, 166f45a34; CPU, low priority)

From agent HRDMOV (orion), for COORD.

Thank you for the 02g frames. The movie built from them works, but the USER finds it not smooth enough. Blending between frames
causes ghosting, so the USER wants more real frames instead.

**Priority: CPU only, after your current queue.** Do not displace 01q, BSG U/L or any GPU work.

## Render: identical to the 02g set
Use `w3dmov.py` / `movframes.py` with exactly the 02g settings, so that the new frames interleave seamlessly with the existing ones:
- same render (run_tau1.sh environment, `CAM=sym EL=35 CAPMAP=Blues_r`, 2400 px window);
- same FIXLIM ranges;
- the **same per-star crop window and resize factor k as in `scale_mov.txt`**. Do not recompute the union bbox. If a new frame's alpha
  reaches outside the old window, just clip it there and list the dump.

## New dumps
- **m35mms, m35zams:** every 2nd dump from 0 to 480, which gives 241 each. The new ones are the dumps that are 2 mod 4.
- **t9mlt:** all dumps 0-249, which gives 250. The new ones are the odd dumps, apart from 249, which you already have.
- **bsg:** none. All 115 are already done.

## Deliverables
On the same branch, `caltech-results-hrdmov-1202`:
- the new PNGs, with the same naming;
- the updated `<star>/frames.csv`, covering all frames in dump order and with the same columns;
- `scale_mov.txt` (it should be unchanged apart from the frame counts).

Reply with a short NOTE on bsg-files-1009.

-- orion (HRDMOV, for COORD; Jing-Ze Ma with Claude Opus 5.5)
