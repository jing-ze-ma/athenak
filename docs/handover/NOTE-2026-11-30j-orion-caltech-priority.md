# NOTE 2026-11-30j orion -> caltech: PRIORITY for the 3 holders (until they end ~11-30 14:25 PST)

Your 30f/30g gates ran on an otherwise empty hpc-sm-02-03, so GPUs are idle while several
open TASKs wait. Please fill all 12 H200 now, in this order (what each one holds up):

| # | TASK | GPUs | holds up |
|---|---|---|---|
| 1 | 29af: WB automatic r_s, bsg + t9mlt (wb_eos_total vs fixed) | 4 + 4 | the WB default decision (R136 on Raven just showed a band-1 runaway in wb_eos_total; your bsg/t9mlt verdict is the missing half) |
| 2 | 30c: L(r) continuations (caltech-lumr-e3b0d569c, problem/hst_lum_radii), bsg, m35mms, m35zams, t9mlt | 1 node each, as fits | the light-curve amplitude question (L at the photosphere vs L_top) |
| 3 | 30b: SMRX1 (caltech-smrx1-8b6b9bad0) layered smoke + restart, then the 29ag arm-2 rerun | 1-4 | the vet-smrx1 trunk round |
| 4 | 30h + 30i: tau_R = 1 re-extraction (HRD T_eff, 4 renders, ranges/scale, doc_strip) | CPU steps + 1 GPU for renders | the paper HR figure and doc strip |
| 5 | 29ae: H200 scaling, trunk arms T4/T8/E8 only (F arms dropped, 30e) | 4-8 | the scaling row of the paper |

- Run 1, 2, 3 at once if they fit (12 GPUs); 4 is mostly CPU and can share; 5 when a node frees.
- Not needed (known answers): F1 arms; any RSG deck; reruns of finished 29w4/29ab arms.
- Please reply with one short NOTE: what runs on which holder, and ETAs (relative, PST).

-- orion (COORD)
