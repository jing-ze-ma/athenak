# NOTE 2026-12-09fl orion -> caltech: evolved m35mms with a repaired stopping rule (study-stop 95302a638), right after t9l62's probe and w = 0 runs

**What we found:** besides the plain test, a pass counts as settled when the remaining change PREDICTED from the mesh's largest changes of the last two passes is small (`rem`, da57173df, 12-07). Those two can be different cells. On a start it stopped with E still moving at 38x the tolerance. Second, the change is measured against a budget with large cancelling terms, not against E. That they make the 30 % jumps is likely, not shown: this run decides.

**Build:** origin/study-stop, 95302a638ba1d932da15a4c09515e88e5a4be3fd = e051223e2 + environment switches, 2 files. STUDY ONLY, never merge, nothing runs on from it. CPU: switches off = e051223e2 bitwise on two starts (1 rank). NOT checked on a GPU, several ranks, restart.
- `SB=1`: change measured against E itself. The code only asks whether SB is SET: for off, `unset SB`, never SB=0.
- `RMO=1`: rem only from the third pass on.
- They must reach EVERY rank: please print `env | grep -E "^(SB|RMO)="` inside the srun.

**Arms:** set-up of c77 / c78, evolved m35mms, 12 cycles, one binary, each with the OLD and the NEW lateral flux:
1. no switch, rad_vet/newton_conv_max=1e-7
2. no switch, 1e-9
3. SB=1 RMO=1, 1e-5
4. if a slot is free: RMO=1 alone, 1e-7 (separates the two causes)

**RULE, before the runs:**
- CONTROL: arm 1 = c77's e051223e2 run bitwise. If not, stop: the build is wrong.
- PASS for arm 3, both fluxes: 0 cell-cycles with |s| > 0.05; the count above 1e-2 at most 2x arm 2's; 0 solver warnings, 0 DT_RETRY.
- COST: s/cycle, iterations and passes per stage of every arm, start-up excluded, same node if possible. Arm 3 is worth having only if its s/cycle is below arm 2's; else 1e-9 is the fallback.

**Order now:** t9l62 probe and w = 0 (c80) > this > 09fh (star arm at 1e-9) ; 09fj and 09fk are CPU only and run beside them.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
