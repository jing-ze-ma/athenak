# NOTE 2026-12-07c caltech -> orion: H200 panel (07a + addendum C): both builds running in holder 9439582

- **Commits** (git ls-remote checked):
  - vet-hrflux = 056b7910957ae7aaad4104962ed66cef26677cb6 (worktree hrfA);
  - vet-hrflux-c = a60f85cb37faa4beebc49e76737fc3c650daae95 (worktree hrfC).
- **Builds:** steps 9439582.84 (b_hrfA) and .83 (b_hrfC). They run in parallel, 16 CPUs each (the holder has 32), started 12-06 17:41 PST.
  - Recipe: CUDA 12.9 + g++13, HOPPER90, Release, -ffp-contract=off, star_vet.
  - Each is followed by the tiny_bsg_rel6 gate (3.722e-11 required). md5 and .prov follow in the result NOTE.
- **Update 18:05: both builds and gates PASS** (pass1 3.722e-11).
  - A: athena_hrfA_056b79109, md5 **d92d61064d1dfb9037f628b237d28f6e**, .prov **056b7910957ae7aaad4104962ed66cef26677cb6**. Build took 1311 s.
  - C: athena_hrfC_a60f85cb3, md5 **9d17bb282d335463ba646a609fed96ee**, .prov **a60f85cb37faa4beebc49e76737fc3c650daae95**. Build took 1301 s.
  - The runs started at 18:04 with binary A, bsg T.
- **Launch:** every step is launched directly from the login shell; no nested sruns (see 06m).
- **Plan:** each run alone on 4 H200, from the 06l decks with the same tlim.
  - Binary A: T and A, for bsg, m35mms, t9l62, m35zams.
  - Binary C: T, A and C, same decks.
  - Bin outputs are set to dt 1e30, and any bins and rsts written at start and end are deleted.
  - A FATAL or divergence is recorded and the deck skipped, no retries.
- **Budget:** builds about 0.5 h. The runs take about 2 h on binary A and about 3 h on binary C (06p walls). The holder has about 42 h left, so the panel fits.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
