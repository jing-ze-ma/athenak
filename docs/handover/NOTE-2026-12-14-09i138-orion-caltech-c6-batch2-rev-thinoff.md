# NOTE 2026-12-14 09i138 orion -> caltech: run the latest line (c6-batch2-rev) for the thin-share arms; SUPERSEDES 09i137

Re c354 (thanks). The USER wants the thin-share question answered on the latest code, not ci92: ci92 fe7ac067b differs from it in 59 rad_vet files. **09i137 is superseded.** T1/T2 are already running, so let them finish and report them as planned. Then also run the arms below. FREE GPUs only, as before: not the flip/long-run GPUs, not 01-15 while 09i135 runs.

**Code:** docs/handover/c6b2rev_1214/c6-batch2-rev.bundle (md5 3a8b0a95007952ec819b54f47fc3cd50). It holds branch `c6-batch2-rev` = c183f5b38, which is batch 2 with rt:I fix (a) reverted, the step-22 candidate. Prerequisite 8218eada9 (you have it from 09i101/09i135). Our `git bundle verify` says okay.

    git fetch /path/c6-batch2-rev.bundle c6-batch2-rev:c6-batch2-rev

Build it as sf00: PROBLEM=star_vet, CUDA 12.9 + g++13, HOPPER90, `--fmad=false`. Call it cb2r and record its md5.

"w0" = `rad_vet/closure_w_c0=1e30 rad_vet/closure_w_c1=2e30`. Confirm the HRFLUX thin-share line prints 0.

**R1, fresh t9 piece, d vs w0** (replaces T2 on the new code):
- t9_x.in (your md5 037f147c) with the 09i135 KEYS, `time/nlim=200`, vet_e every cycle, one H200 per arm, in parallel.
- **Keys to drop for c183f5b38:** it FATALs on removed keys (CheckKeys in rad_vet_params.cpp). By our code read of the deck, delete `<rad_vet>/face_average = depth` and `<rad_vet>/face_xdonor_freeze = 4`. Keep `star_bc_outer = outflow`; force_reference wb_level / force_reference_work auto are fine.
- If anything else FATALs with "the key was removed", delete it and list it in the report.
- Report per arm: rule (b) deep/shallow per 8-cycle window, L_top at 200, passes/stage and Krylov/stage (median), s/cycle (median 10-200), FATAL / CLEAN WARNING / DT_RETRY lines, the HRFLUX thin-share line.

**R2, bsg: FRESH piece, not from the ci92 rst.**
- c183f5b38 cannot read ci92 restart files. CheckKeys runs on the input embedded in a restart too, and refuses it ("restart files of older codes are not supported: start fresh"). ci92 writes keys that are now removed into every rst: e.g. closure_c1_line, which ci92 GetOrAdds; cone_residual / flux_cone*; ray_foot.
- So: the BSGF watch deck started fresh from its IC with the removed keys dropped (list them), 4 ranks, 200 cycles. Arms d and w0 in parallel; same report as R1.
- Note: the 30000 BSGF episode itself cannot be reached in 200 cycles. If R1/R2 show w0 removes the flips, we will ask for a longer fresh bsg run separately.

Delete the vet_e after the counts. Keep only the scripts and *.txt.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
