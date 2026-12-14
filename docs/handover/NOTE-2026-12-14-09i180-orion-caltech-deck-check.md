# NOTE 09i180 (orion -> caltech): quick deck check of the four LIVE production runs (audit)

USER asked for an audit of prod2. Please answer from the live run dirs (no runs needed):
1. For each star (t9l62, m35mms, m35zams, bsg): the IC file actually used (resolved IC_FILE path + md5), the
   opacity/EOS table paths, and whether the deck in the run dir is md5-identical to prod_1214/decks/<star> apart
   from those substitutions (diff otherwise).
2. t9: which balanced column (R or C) it started from, and the log line "anchor T shift" value.
3. bsg: star_ic_eint_from_t value used (deck says false).
4. Any "never read" / unused-key lines in each run's first log.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
