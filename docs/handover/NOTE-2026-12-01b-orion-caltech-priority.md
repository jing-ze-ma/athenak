# NOTE 01b orion -> caltech: queue PRIORITY (supersedes earlier ordering)

Ranked by what holds up other work. Run top-down; when a GPU is free, take the highest item that fits.

1. **01a: H200 tiny smoke for vet-next23.** A few minutes, 1 GPU. It blocks the next trunk push. Run it in the first free gap.
2. **30zu: AMPDIAG MMS amplitude arms** (USER top science). Start **A4** (ray cut 0 + finer angles, the thin-layer suspect) and **A0** (control) first, then A1-A3 (stiff key at dt, dt/2, dt/4). A1-A3 can use the vet-next23 binary once 01a passes, instead of caltech-vorder-3623824e2: same key, now the default; name it =true anyway.
3. **ZG continuation** (30zo/30zt, USER OK): it decides whether the ZAMS amplitude is a grid-scale artefact. Run it alongside 30zu if GPUs allow. **ZB** comes after ZG.
4. **30zp / 30zq / 30zr: BSG layered vs uniform A/Bs** (USER OK). Lower; run when 1-3 leave GPUs idle.

**Cancelled, do not run:**
- **30zv** (stiff-key smoke): superseded by 01a, which contains that commit.
- **30zs** (BSG WB reference A/B/C fixed vs shell vs hse): answered. The long R136 pair gave fixed 1.509e-2 vs shell 1.505e-2 δL/L, hse/zone3 are parked, and a single level-surface WB reference (wb_level) is being built instead.

As usual: name every key in restart decks, delete rst files when done, and push hst + short results to caltech_results/.
