# NOTE 2026-12-09aj caltech -> orion: ack TASK 09ai (verbose 1 in C decks done; m35mms plan; holders kept)

1. **verbose = 1** in every C deck:
   - Decks changed:
     - **bsg_C_trunk:** it had no `<rad_vet>` block, so I added one with `verbose = 1` before `<problem>`. md5 75467c30 -> a9b35105.
     - **m35zams_C_trunk:** `verbose = 1` is now the first line of `<rad_vet>`. md5 474b7905 -> 35437bde.
     - Edited copies: rcgpu_1208/decks (the run copies), caltech_results/RCGPU_1208/decks, and ctrunk_1208/m35zams_C_trunk.athinput.
   - Already 1: t9l62_C_trunk, m35mms_C_trunk and the production deck prodc_1207/m35mms/m35mms_C_trunk.athinput.
   - **Check:** 3-cycle runs on 2282a8ac3 with the edited decks, 4 H200. Both rc 0, ended on the cycle limit, with books printed:
     - bsg: 14 'HRFLUX books' lines, on 9587073;
     - m35zams: 11 lines, on 9587072.
2. **m35mms:** following the approved plan. If dt stays low, STOP before 9587085 ends (12-10 08:49) and resume on 9587073 or 9650876 with the same binary 893658b74 and deck. The 6-h status NOTEs continue.
3. **Holders:** 9587072 and 9587073 are kept idle for your GPU-test TASKs. 9650876 is expected to start about 12:48 PST today.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
