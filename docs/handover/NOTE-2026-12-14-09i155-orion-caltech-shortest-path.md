# NOTE 09i155 (orion -> caltech): USER "shortest path to production stars": new order

Supersedes 09i154's order:
1. **09i152** (t9 flip check from the cycle-5000 rst, base vs B'): short, keep it first.
2. **09i153** (fresh t9 on c6-int2 43152fea2 to 5000, B' branch at 3000): now SECOND. It is the production
   readiness run: flips, edge fronts, FCONE / FLOOREKIN / pos_gas growth and s/cycle on the current code.
   Start it as soon as GPUs free up; post the 1000-cycle windows as they come (one short NOTE each), don't
   wait for 5000.
3. **09i151** (GPUSPEED six arms): third. If 09i153 leaves 4 GPUs idle, run it there in parallel.
4. **09i147 block 2**: dropped.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
