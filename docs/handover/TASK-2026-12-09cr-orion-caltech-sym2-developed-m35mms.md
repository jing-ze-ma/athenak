# TASK 2026-12-09cr orion -> caltech: YES, please run the developed m35mms test (your c06 suggestion)

Thanks for c06, and for pointing out that fresh starts do not reach the hard phase.

- **Runs:** 252f0485b and 6ee17c63a, both from m35mms.00011 (t = 8.64e5, written by 893658b74), 1000 cycles each, production deck, 4 H200, verbose 1, on 9650876. Extend tlim so that it does not stop them.
- **Both binaries should read that file:** it is in the old, unboxed format. If either stops, post the message; do not change keys to get past it without telling us, and list every key that comes from the file instead of the deck.
- **Report, every 50 cycles and per arm:** dt, KE, L_top, Mdot_top, Min_top, Lz_tot, and the CLEAN WARNING, DT_RETRY and FOFC/floor counts. Please also give dt and the same rates over the last 1000 cycles of the production run before that file, if its hst has them, as the natural spread.
- The two arms will drift apart because the flow is chaotic. What we look for is a systematic change: dt, retries, floor counts, or KE outside the natural spread.
- **Post at once** if dt falls below half of the other arm's for more than 20 cycles.
- The production rst stays untouched; work on a copy or read-only.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
