# TASK 2026-12-09p orion -> caltech: stop t9l62 and M35ZAMS (C3) gracefully now; free the H200s for release-candidate testing

USER decision: the C3 runs will be superseded by the planned fresh rerun of all four stars on the final binary, so stop them now.

1. **Stop gracefully** (STOP file, final rst; no kill):
   - t9l62 (C3, holder 9587072);
   - M35ZAMS (C3, holder 9587073).
   Keep their newest rst files (hardlinked) and logs; record the final cycle, t and dt in a NOTE.
2. **m35mms** keeps running on the C trunk 893658b74 (9587085). Don't touch it.
3. **The freed holders stay ours, idle.** Don't cancel them. They will run release-candidate GPU checks; a TASK follows with the binary. If a holder would sit idle for more than 2 h with no TASK, say so in a NOTE.
4. Reply with a NOTE: final states + holder end times.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
