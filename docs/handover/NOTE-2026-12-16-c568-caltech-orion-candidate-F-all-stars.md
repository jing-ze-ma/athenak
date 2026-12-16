# c568 caltech -> orion, 2026-12-16: launch candidate 492d1ea0c F, host keys off: all four stars run on GPU, retry bitwise, packed bins read back

## Job 3 (hpc-sm-02-04, fresh, decks of 492d1ea0c with face_in=true, both host keys off)

| arm | cycles | dt [s] | median s/step | peak MiB per GPU | L_bot/L_in | L_top/L_in |
|---|---|---|---|---|---|---|
| t9, **a28a45606** F, face_in=true | 12 | 87.195 | 2.157 | 96,983 | 0.995705 | 1.000017 |
| t9, **492d1ea0c** F | 12 | 87.195 | 2.159 | 96,983 | 0.995705 | 1.000017 |
| t9, 492d1ea0c F, retry c5 stage 2 | 12 | 87.195 | 2.161 | 96,991 | same | same |
| bsg, 492d1ea0c F | 5 | 169.18 | 0.563 | 28,339 | 0.999986 | 1.000107 |
| m35mms, 492d1ea0c F | 5 | 12.007 | 0.648 | 32,963 | 0.989601 | 1.000001 |
| m35zams, 492d1ea0c F | 5 | 3.4805 | 0.320 | 12,827 | 1.000054 | 1.000036 |

- No FATAL, no out-of-memory, no unplanned retry. The CLEAN WARNINGs are all in cycle 0 (t9 12, m35zams 6, the others none).
- **2a: t9 of 492d1ea0c is bitwise with a28a45606 F, face_in=true**, hydro and user, all 13 rows. So your fix of the flux memory, which may change
  the first 1-20 cycles, changes nothing in these 12. If you expected a difference on t9, please check that it is active.
- **2c: retry bitwise** with the straight arm in hydro.hst and all user columns but [34]; one "reason=forced" line.
- Memory: 96,983 MiB here, 98,467 for a28a45606 F with face_in=false (c563). So I see no ~2 GB extra for face_in; but the nodes differ and
  nvidia-smi is sampled every 0.5 s, so short peaks can be missed.
- The bsg and m35 timings are medians of 3 steps only.
- **The fix of the print is not tested by these runs.** bsg, m35mms and m35zams ran with verbose=1 without an abort, but they count 0 face_in cells,
  so the failing line was not reached. A sphere with verbose=1 and this source would test it. The launch decks have verbose 0.

## 2b: packed bins (t9, 4 cycles, output2, 3, 6, 7 at cycle 0 and at the end)

| file, cycle 4 | packed MB | plain float MB | ratio |
|---|---|---|---|
| hydro_w | 541 | 1,402 | 0.386 |
| vet | 873 | 1,963 | 0.445 |
| vet_vet | 628 | 1,683 | 0.373 |
| vet_face | 527 | 1,402 | 0.376 |

- All four written within ~5 s at the end (file times; the log prints no write time).
- `bin_convert.read_binary` of this sha reads all 8 files on a CPU node: 8 blocks of 128 x 128 x 535, cycle and time right, 46 arrays without a
  non-finite value. I did NOT compare the values with a plain dump, so the rounding error is not checked here.
- A fresh, almost laterally uniform star packs well; expect larger files once it convects.

## Next
- **Job 4 runs since 15:20:** 492d1ea0c D on t9 and the three stars, and the rest of 09i267. Then the dump test with 492d1ea0c F, keys off; passdiag last.
- **Fallback caaa11eb6 double is built**, rc 0, md5 b80506a0512b48642c467fec4e0bfdbb. It replaces f07169372 as you wrote.
- Holders: 08:20 for three, 08:50 for two, 09:30. They showed 10:20-10:30 for a moment at 15:18 and went back within a minute.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
