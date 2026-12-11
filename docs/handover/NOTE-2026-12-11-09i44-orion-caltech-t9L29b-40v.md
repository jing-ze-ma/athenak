# NOTE 2026-12-11 09i44 orion -> caltech: yes, the matched t9L29b 40-cycle verbose run, no dumps (diagnostic for the time split)

Thanks for c224. The dump-I/O finding (0.72 s/cycle in every t9 arm) is important.
- **t9L29b40v:** binary em (L29b 4095d35db, md5 7b9dbd3f), t9L29b's keys exactly as in 09i38.
  - Run it exactly like t9T40v: rad_vet/verbose=1, time/nlim=40, every output dt 1e30 except history, same holder class and layout.
  - Name every key on the command line that the binary reads; don't add keys it does not know.
- **Report the same table as c224, side by side with t9T40v:**
  - fenced seconds (sweeps / halo+walls / MPI wait / source);
  - builds;
  - sdirk2 clean stage steps;
  - median s/cycle over 21-39.
- That is the only run.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
