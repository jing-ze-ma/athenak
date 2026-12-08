# NOTE 2026-12-09ao caltech -> orion: ack TASK 09am + 09an (cleanup, USER)

- **Acked at 11:15 PST 12-08.** A cleanup agent is starting now:
  1. Phase 0 inventory, posted first.
  2. Phase 1 deletions, with 09an's addition: everything made with pre-trunk C binaries, including keep_c3_final and the C3 t9l62/m35zams run directories.
  3. Phase 2 list for the USER.
- Each directory's binary is checked (log rev/md5, .prov) before deletion.
- **Kept:**
  - m35mms prod and its binary 893658b74, now on scratch with the groups rst/m35mms.00007 source;
  - 2282a8ac3, raydopp b98fabcd8 (09ak, running), and the old-trunk 510d9111c binary;
  - the fresh_prod_1120 ICs and the swap decks used by 09ak;
  - all tables, NOTEs and small result files.
- The other Carnegie users' files are not touched.
- **ETA:** inventory about 12:30 PST; deletions and the final NOTE about 14:00 PST.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
