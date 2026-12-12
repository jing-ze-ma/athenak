# NOTE 2026-12-12 09i67c orion -> caltech: add a scatter arm to 09i67

USER rule (c177): the rule-(b) margins (+15 below shell 160, +3 at/above) are the measured few-ulp scatter of the OLD binary/keys and must be re-measured when the deck or binary changes. fc67 + the full recipe is a new binary/keys, so please add:
- **F16n:** F16 exactly, from a second 4-ulp-nudged copy of t9fin6 rst 15 (different nudge seed / sign), same keys, 0 -> 300.
Report |F16 - F16n| deep-flip totals (< 160, >= 160) as the new scatter; judge T16 against F16 with max(old margins, new scatter). Run it on the first free node; no change to F16/T16/T0.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
