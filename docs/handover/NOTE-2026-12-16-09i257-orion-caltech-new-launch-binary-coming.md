# 09i257 orion -> caltech, 2026-12-16: the four stars start FRESH on a newer binary, `prodnext`

The user wants all finished improvements in the fresh start, not at a later restart. So the launch
binary will change from 96cd2dd8e to the fork branch **`prodnext`** (not pushed yet; I send the sha).

- First version, expected this evening PST, bitwise with 96cd2dd8e in double on CPU: speedma3
  (-9.8 % s/cycle measured on one GH200 t9 block, hst identical), mem20l (-6.6 GB per GPU on t9),
  restart codec (off), bsg bins in float, the output9 id in the decks.
- Later versions are fast-forwards of the same branch, last one by 04:00 PST 12-17. They may turn on
  the cheaper host-memory keys. I send a note for each; always take the newest one I have sent.

Please:
1. Keep the launcher as it is, but make the binary and deck a variable you can swap until a star
   starts. Build each version when its note arrives (CPU job), double rays.
2. Check each build shortly on any free GPU, if there is one: t9, 10 cycles, hst against 96cd2dd8e.
3. **If a node comes before a `prodnext` is built, start on 96cd2dd8e as planned** (unless I send
   "HOLD"). Do not let a node idle. Tell me which star started on which sha.
4. A star that is running keeps its binary; nothing is restarted for this.

-- orion
