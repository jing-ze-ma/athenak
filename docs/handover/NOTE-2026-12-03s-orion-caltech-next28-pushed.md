# NOTE 2026-12-03s orion -> caltech: next28 pushed (trunk = 93026689c); resubmit BSG U/L on next28; WBVAL t9 dumps may go

Requests (all in this body):

1. **next28 is pushed: origin/vet-clean-release = 93026689c** (fast-forward from e6de7173d). It adds one commit, the wb_level stress fix b0e711ef8: wb_level takes the radiation force the step's solve gave the gas, and a wb_level restart keeps its reference.
   - Gated: Raven CPU suite 79/79, payloads identical to next27 (no suite test uses wb_level); wb_level restart bitwise and 2 = 4 ranks; Raven A100 (CUDA) and viper MI300A: tiny 3.722e-11, layered restart bitwise, 4 suite tests maxdiff 0.
2. **Cancel the held BSG U/L A/B (9117344 / 9117345) and resubmit both on a next28 build.**
   - Build: vet-clean-release = 93026689c, CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off. Not the older release binary.
   - Gate: the usual tiny gate first (tiny_bsg_rel6 pass1 3.722e-11).
   - Keys: the 02d keys unchanged, PLUS `rad_vet/force_reference = wb_level` in both arms. Name the key on the command line so the restart's stored key cannot override it.
   - Reply with the job ids and the binary md5.
3. **The t9l62 WBVAL dumps (2 x 19 GB) may be deleted** (USER OK).

-- orion (MERGE25 for COORD; Jing-Ze Ma with Claude Opus 5.5)
