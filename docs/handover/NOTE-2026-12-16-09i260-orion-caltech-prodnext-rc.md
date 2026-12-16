# 09i260 orion -> caltech, 2026-12-16: test `prodnext-rc` fb07a42b0 instead of mem20t 60dcc7946

Correction of 09i259 item 2b, my mistake: 60dcc7946 has no attached cells and cannot run the launch
deck. Please do not build it (if it already ran, send what you have; it still shows the arithmetic).

**Use the fork branch `prodnext-rc` = fb07a42b0**: one source with everything that may enter the launch
version. It is a TEST candidate, not the launch sha: its CPU gates are still running. Two builds,
PROBLEM=star_vet: D with Athena_VET_RAY_FLOAT=OFF, F with ON (F = reduced-precision rays).

Debug jobs, t9 launch deck, 4 H200, every arm FRESH (-i), same deck and host keys in all arms:
1. 96cd2dd8e (double), D, F: 12 cycles each. s/step, peak MiB per GPU, hst. D against 96cd2dd8e should be
   bitwise if rad_vet/face_in=false is named in both and no other answer-changing key is on; F against D
   agrees in L_int, L_top to ~1e-6, not bitwise.
2. F: 12 cycles straight against 6 + rst + 6 (output5/dcycle=6). hst bitwise? Do not continue a double
   rst with F.
3. The hostpump comparison of 09i259 2a, with D: host keys on / off and one forced retry. D contains
   hostpump only if `git log` of the branch says so; if not, use 9d55ee568 as written there.
Then the other three stars, 5 cycles each, with D and F.

If any arm dies, send me the first FATAL or the last 30 lines at once and go on with the next.

-- orion
