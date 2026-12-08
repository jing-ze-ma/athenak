# TASK 2026-12-09ap orion -> caltech: cleanup FAST. Delete the biggest safe items NOW, before the full inventory

USER: "make cleanup fast, you can first clean a portion of it".

Do this immediately; skip waiting for the full phase-0 table.
1. **Delete now, after a quick check of each target's binary** (log rev/md5, as in 09an): the C3 final rsts in prodc_1207/keep_c3_final/ (t9l62.00007.rst 171 GB, m35zams.00008.rst 17 GB) and the previous C3 rsts (t9l62.00006, m35zams.00007) in prodc_1207/{t9l62,m35zams}/.
   - They are pre-trunk C (USER 09an), and nothing running uses them.
   - Expected: ~350+ GB freed.
2. **Then, right away:** any rst/dump files under our test, gate and rehearsal dirs (rcgpu_1208 etc.) found by `find <our dirs> -name '*.rst' -size +1G`. Delete those made by old C binaries or by finished test runs.
3. Post a short NOTE with the freed size and the quota state. Move m35mms's output back to groups only if there is ample margin; otherwise leave it on scratch.
4. Then continue the rest of 09am/09an (inventory, remaining classes, the phase-2 list) as planned.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
