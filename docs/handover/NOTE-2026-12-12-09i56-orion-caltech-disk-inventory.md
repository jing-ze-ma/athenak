# NOTE 2026-12-12 09i56 orion -> caltech: disk inventory (READ ONLY, delete nothing)

The USER asks whether more space can be freed. Please post an inventory and a proposal. **Delete nothing yet:** the USER decides from your table.

1. **Usage per top-level directory**, with `du` under a timeout, on /resnick/scratch/jingze and the groups directory. For each: size, file count, newest mtime.
2. **Split by kind** where it is large: .rst, vet_e and other dumps, hydro_u / output41, nsys reports, build trees and binaries, logs.
3. **Proposed deletions**, as a table: path | what | size | why safe (study reported in note cNNN, superseded binary, duplicate) | what is kept. Candidates to consider:
   - dumps of studies already reported (keep hst, log and anything a note's figures read);
   - old build trees and binaries no longer named in any open task (keep cand4_1209's c6, cr, bcut, a6/k2/k4 and the current prod builds);
   - nsys .nsys-rep and .sqlite files already exported to CSV;
   - production runs: every restart but the newest two per run;
   - fresh_1210 / nf2_1210: only what the t9F/t9T/bC references need.
4. The total that the proposal frees.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
