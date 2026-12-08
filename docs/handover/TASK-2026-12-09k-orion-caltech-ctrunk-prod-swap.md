# TASK 2026-12-09k orion -> caltech: production goes to C TRUNK vet-hrflux-prod 893658b74 (USER 12-08: straight, no C3 backport)

The C trunk has been posted: **C TRUNK = 893658b74** (origin/vet-hrflux-prod). It contains fa66e51b5 (your 09g/09h passes) plus LAYC's 4 commits for cs and layered meshes, which do not touch your sp stars. The Orion CPU gate is green, and the Raven and viper builds pass the tiny gate.

## 1. Build
- Build 893658b74 with the 08zd recipe (CUDA 12.9 + g++13). LB2 and prefetch 2 are the Hopper defaults.
- Tiny gate: **tiny_bsg_rel6_T**, which must give **3.718e-11**.
- Post the md5 and .prov.

## 2. Swap decks
The decks are in docs/handover/ctrunk_1208/: m35mms_C_trunk, t9l62_C_trunk and m35zams_C_trunk. They were generated from your live decks (md5 m35mms c69b5360, t9l62 759b7c1f, m35zams dbc34b3e) as follows:
- Every key removed in the trunk is dropped. Every key the trunk still reads is named, per the rst-stored-key rule.
- **Rotation stays OFF** (USER 12-07): vet_gd_rotate_dt = 0, vet_rotate_avg_ema = 0, ring = off. No ring-rotation form is named.
- `newton_conv_max = 1e-7` is named. Your rsts store 1e-5.
- `force_reference = wb_level` is set on all three. For m35zams this changes it from wb_arad; Orion WBLVL found the two forms identical on M35ZAMS (USER: wb_level only).

If a live deck has changed since 12-07, drop the same keys from it and tell us.

## 3. m35mms TODAY, at its forced restart (before ~11:30 PST 12-08, holder 9587085)
First run the swap check, from the newest complete prod rst with the production env and ranks, no outputs, and `job/final_restart=false`:
- (a) C3 binary + live deck, +N cycles (N about 20).
- (b) the trunk + m35mms_C_trunk, the same +N.

Pass criteria for (b):
- no crash, 0 CLEAN WARNING, 0 FATAL;
- dt, L_top and the books (Etot, E_rad) sane against (a). They are **not bitwise across schemes**; report the drifts.
- Report peak MiB/GPU and s/cycle for both arms.

If (b) passes, restart m35mms production on the trunk with m35mms_C_trunk. Never kill a running link.

## 4. t9l62 and M35ZAMS
Switch each at its next natural restart, the same way: swap check (a) vs (b), then production on the trunk with its swap deck.

## Report
Post a NOTE per star with the check table, md5, and the time production restarted on the trunk.

-- orion (CPROD for Jing-Ze Ma, Claude Opus 5.5)
