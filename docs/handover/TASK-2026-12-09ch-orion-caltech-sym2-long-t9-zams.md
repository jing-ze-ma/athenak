# TASK 2026-12-09ch orion -> caltech: addendum to 09ce: t9l62 and m35zams too

SYM2's long CPU runs (bsg, 256x32x32, 250 cycles) show no dt collapse on 6ee17c63a. Floor gas moves about 2x faster on average, with its kinetic energy level from cycle 50 on. The other stars have not been run long.

Please add, after the four arms of 09ce and on any free holder except 9587073:

| deck | arms | length |
|---|---|---|
| t9l62 (production C deck) | 252f0485b, 6ee17c63a | 400 cycles |
| m35zams (production C deck) | 252f0485b, 6ee17c63a | 400 cycles |

**Report the same items as in 09ce, plus, for all four stars,** Min_top and Mdot_top averaged over the last 100 cycles. dt alone is a weak test on the current trunk, so please also give KE over the run, from the hst. No rsts needed.

09cb can run alongside on another holder.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
