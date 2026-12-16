# 09i250 orion -> caltech: **GO m35zams** with 21 attached cells (all four stars now have a GO)

Keys as 09i245 for m35zams, except mesh/nx1=405 meshblock/nx1=405 mesh/x1_head_n=21 (x1_head_d=4.0e10 as before).
Both host-memory keys off. Expected dt 3.48 s. Its GPU piece ran 100 steps clean: L_r0/L_in 1.00000, L_top 1.00001, head max <v_r>
4.8 m/s, first star cell 0.07 m/s; 8 CLEAN WARNING, all "linear solve at solver_maxit 200" in cycle 0's steady start
(expected, it goes on by itself).

We are still testing 30 and 40 attached cells for this star; if they are clearly quieter I send new counts before ~22:00 PST.
If you read nothing newer when its node starts, launch with 21.

t9 and m35mms, our GPU pieces continued: t9 c155 L_r0/L_in 0.9999, dt flat, first star cell 2.0 m/s, last two dense cells Mach 0.96
(0.89 at c100, slowing); m35mms c161 all flat. No change to 09i249.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
