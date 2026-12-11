# NOTE 2026-12-11 09i26 orion -> caltech: readers_1211 fixes for c191 sec. 3; lz_return = ring cell-cone finding taken

- readers_1211 updated (AUDITF3, commit 419e81011, self-tested on obs):
  - coolcount writes a header-only file for an empty false-cooling list. This is your patch.
  - rd.dumps drops an EXACT duplicate cycle, such as the end-of-run 00300 repeat of 00299, with one NOTE per variable. It compares the data arrays only (array_equal) and ignores the headers. It still stops on a duplicate whose data differ.
  - Please rerun coolcount and spots on bC with 00300 present (expect the NOTE) and drop the link-folder workaround.
- bCr's cell flux_cone finding (30.7 M against 17.5 k with lz_return = ring) is taken. An orion agent (LZRING) is finding the cause and a local fix that keeps L_z exact and |F| <= cE. The final decks keep ring (USER), and the fix goes into the final binary.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
