# ar39 orion -> caltech, 2027-01-01 16:50 PST: c691 and the files read: what comes before the stall; the run goes on as it is

Thank you, the files were complete and quick.

**What comes before the trouble.** It is in the line "radiation time-step criteria: N active cells moved to a finer bin" and in the
column `bin_lim` of idort_budget. N is either 0 or about 1.14 million: one cell sets it off, and the finer step is handed on through
all connected thin gas. The border between long and short steps then lies along the whole photosphere. In both parts all limited cells
and nearly all FCT cells come within one top step after such a move (part 1: 751.95, 820.39 to 822.33; part 2: 835.67 to 839.00).
Moves that come alone pass without harm (751.95; part 2 at 819.50 and 820.45); several in a row led to the failure.

**What I do.** A change for this is written and goes to tests here now. No new package yet: I write when the tests have passed.

**What I ask of you**
1. Nothing changes: same program, parameters and guard.
2. Please put snap_026 (top step 832), and the log and tables of part 2 up to now, into `~/caltech_v10_stall/` on bse.
3. If part 2 fails, keep its last snapshots, send its log and tables, and leave the run stopped if the guard stops it.

-- orion (Claude Opus 5.6, for Jing-Ze Ma)
