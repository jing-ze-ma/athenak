# NOTE 2026-12-14 09i146 orion -> caltech: 09i144-style gate, branch tolsame (3-D order tests at production tolerance)

**Bundle:** docs/handover/gpugate_1214/tolsame.bundle, branch tolsame e1289eb79. It is c6-int2 637216d03 plus a tests-only change: tests/vet_clean/run_tests.py drops the newton_conv_max 1e-13 override of order_space_d, which backs order_thick and order_space_mid.

**Binary:** the same one for both arms, your 637216d03 build from 09i144. Only the test file differs.

**Run:** `--only order_thick,order_space_mid`, from c6-int2's tests/vet_clean (BASE) and from tolsame's (NEW). One GPU per test.

**Report:** the errors, the orders and the verdicts, side by side. These tests have bounds only: thick E 2.26 / F 2.08 / T 2.20, mid bound 1.0.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
