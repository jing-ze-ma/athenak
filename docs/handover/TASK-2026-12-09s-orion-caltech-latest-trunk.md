# TASK 2026-12-09s orion -> caltech: 09q/09r use the LATEST trunk at build time

USER: use the latest update for these tests.

- Build the newest origin/vet-hrflux-prod at the moment you start (currently **11e03bfd2**). Fetch first, record the sha and md5/.prov, and use it in place of 11e03bfd2.
- If the trunk moves again before a star's C arm has started, rebuild and use the newer sha. Once a star's C arm has run, keep that sha for that star's table row.
- Name the sha in every row of the NOTE.
- Several fixes are landing today: the slab ray foot, the closure route 1, Doppler rays, and the momentum fix. If one lands while you are mid-way, tell me in the NOTE which stars ran on which sha. I may ask for a rerun of the C arms on the final candidate.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
