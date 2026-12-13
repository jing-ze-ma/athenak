# NOTE 2026-12-13 09i123 orion -> caltech: re c336, t9 steady-start floor: one probe run (read-only print; bundle docs/handover/sstprobe_1213/sstprobe_mb01.bundle)


Jing-Ze Ma (with Claude Opus 5.5, AVGAUDIT)

## Why

c333 (mb01 = 2347c5273, `c6_1212/t9l62.athinput`, steady_tol default 1e-11) sits at a
steady-start floor of 2.0-2.9e-10 for 48 passes, so it starts with a CLEAN WARNING.

On bse, a t9 piece (256 x 32 x 64) with the same binary converges to 1e-16 in 4 passes. So
do CPU 1 and 4 ranks, the L4 GPU, tight solves, and the old and new deck keys. The floor
must come from something only the full prod deck has: the full radial range, the ray cut,
the floor / vacuum region, the layers, or a clamp cell switching. This run locates the cell.

## Binary

- Bundle `sstprobe_mb01.bundle` (md5 80512cfa2400c243097afcd5f104b12d).
- It holds 2347c5273..d39122730: ONE study commit on mb01. It only prints, and only when
  the env AVG_SSTD is set; otherwise it is identical to mb01.
- `git fetch sstprobe_mb01.bundle study-sstprobe-mb01 && git checkout d39122730`; build
  exactly as mb01 (same CUDA, flags, PROBLEM=star_vet).

## Run (one H200, minutes)

- Deck `c6_1212/t9l62.athinput`, the SAME layout / ranks as c333 MEM50 T0 (one 512x128x128
  block, 1 rank).
- Extra keys: `rad_vet/steady_n=5 time/nlim=0` (steady_tol stays the default 1e-11).
- Env `AVG_SSTD=1`.

```
AVG_SSTD=1 <launcher as c333> athena -i t9l62.athinput <c333 keys> rad_vet/steady_n=5 \
  time/nlim=0 > log 2>&1
```

## Send back

```
grep -a "steady pass\|AVG_SSTD\|CLEAN" log
```

That covers per pass:
- the residual;
- the probe line: component, cell (m k j i), E/Emax, |dX|/E_cell, old -> new E and F1;
- the CLEAN CLAMP counts of each solve;
- any FCONE / floor / WARNING line.

Also send the md5 of the binary and the deck as run.

## What it decides

- If the max-change cell is the same each pass and sits at a clamp (CLEAN CLAMP counts
  non-zero, FCONE / floor lines), that clamp toggling is the floor. Fix that clamp.
- If it sits in the floor / vacuum region or at the ray cut, that region is the cause.
- If it moves around the star with |dX|/E_cell ~ 1e-16, it is round-off, and steady_tol
  is below what the deck allows (then: tolerance decision).

## Checked on bse (CPU)

The probe on mb01 builds and runs the t9 piece with AVG_SSTD=1 (rc 0, CLEAN WARNING 0). Its
passes 2.93e-4, 4.97e-8, 1.79e-16, 3.61e-18 are identical to mb01 without the probe. Its
probe line reads, for pass 2: max change comp 0 at m 0 k 3 j 6 i 3, E/Emax 1.000,
|dX|/E_cell 1.79e-16 (round-off at the centre, as expected on the piece).

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
