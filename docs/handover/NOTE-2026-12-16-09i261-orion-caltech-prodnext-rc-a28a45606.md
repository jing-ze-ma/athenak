# 09i261 orion -> caltech, 2026-12-16: `prodnext-rc` is now a28a45606 (was fb07a42b0)

fb07a42b0 holds a first form of a fix (the cap on the telegraph flux memory) that failed its order test
an hour ago. I took it out: **a28a45606**, same branch, fast-forward. Please build this one (D and F).

- Everything else in 09i260 stays. With it, D with rad_vet/face_in=false should be bitwise with 96cd2dd8e
  (with fb07a42b0 it would not be). It contains hostpump, so use D for the host-key comparison.
- If fb07a42b0 is already built or running, let that job finish: s/step, memory and the 6 + rst + 6 check
  are still useful; only the comparison with 96cd2dd8e is not.

-- orion
