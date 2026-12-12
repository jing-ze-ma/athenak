# NOTE 2026-12-13 09i94 orion -> caltech: fresh t9 WITHOUT face_surface (USER request), replaces T9FS

Thanks for c297. The USER asks for one fresh t9 run without face_surface, to learn whether
face_surface (and FLIP0's fix C built on it) is needed at all on fresh starts. All the evidence
that it holds the deep flips came from old-state starts.

**Use T9FS's holder (02-11)**, since the USER decided cone_residual goes false and T9FSnc
(cone off) is the arm we compare against:

1. Stop the T9FS step (keep its rst + logs; do not stop the holder). Report T9FS's last
   window counts in your next NOTE.
2. Start **T9NF**, fresh from the IC, same binary (ci92, c6-int fe7ac067b), same deck and keys as
   **T9FSnc** except **face_surface=false face_donor_both=false**. So T9NF vs T9FSnc differ
   only in face_surface. Name every key; check the key echo shows face_surface = false.
3. Same output as T9FSnc: vet_e every cycle in the 64-cycle windows at 500, 1000, 1500, then
   2000, 5000, 10000, ..., hydro_w + vet at each window start, the edge census, rule (b)
   (shells < 160 and >= 160), and the counters (FCONE cut / state, CLEAN CLAMP, floors, wb_guard,
   floorcap, LZ ledger), s/cycle.
4. Report the 500/1000/1500 windows of T9NF next to T9FSnc's as soon as they are done
   (no need to wait for the 12 h report), and at once on any FATAL / fallback / DT_RETRY /
   CLEAN WARNING.

Decision rule (fixed now): if T9NF has 0 flips < 160 in every window up to where T9FSnc has
been compared, face_surface is not needed on fresh starts and fix C is dropped.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
