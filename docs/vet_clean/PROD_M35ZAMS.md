# The M35ZAMS production run (prod_c1, Caltech H200): source and keys

Jing-Ze Ma (with Claude Opus 5.5), 2026-11-30.

The M35ZAMS run (basename `m35zams`, the T42 L5.0 model of Schultz et al. 2022) was started
on 2026-11-24 in `prod_c1_1124/m35zams` on Caltech (4 H200). The bsg and m35mms runs of
prod_c1 use the same binary. That binary was built before the release, so the trunk does
not contain its source. It is kept as:

| what | value |
|---|---|
| source | tag `prod-c1-1124-m35zams` = commit `95813cf85` (branch `caltech-sdorder3-95813cf85`) |
| binary | `athena_sdorder3_95813cf85`, md5 `30d01765970051212176cc2eb81ea034` |
| deck | `IA123_m35zams.athinput` (the corrected wallsym deck), md5 `ad05d1ea8a25a367d63fc364f6ab62ee`; a copy is `docs/handover/ia123rc4_decks/candidate_1124/IA123_m35zams_wallsym.athinput` on `bsg-files-1009` |

`95813cf85` is trunk at `89b05b1c7` plus three solver commits in `rad_vet_time2.cpp`:
the `time2_gtime_slope` stage-2 order fix of sdirk2 (the "sdorder3" of the binary name)
and two floor fixes of the flux state. All three are on the trunk now. The problem
generator is `he_star_vet.cpp`, which is the trunk's `star_vet.cpp` under its old name. It
does not have a separate ZAMS generator.

## Reading the deck with the trunk

The trunk refuses the deck as it is. These names changed:

| production deck | trunk |
|---|---|
| `<problem>/he_*` (`he_seed`, `he_seed_band`, `he_planck_table`, ...) | `star_*`. The old spelling is still read (VetAlias, `parameter_input.cpp`); naming both spellings with different values is FATAL |
| `he_ic_linhao_*` | `star_ic_profile_*` (StarIcKey) |
| `<rad_m1>` | `<rad_vet>` (alias) |
| `time_scheme = hesdirk2` | `sdirk2`; the name `hesdirk2` is FATAL when named in a deck, NOTE when stored in a restart |
| `time2_tableau`, `time2_gtime_slope = true` | removed; the slope fix is always on (`63890db36`) |
| (absent: E paid the whole wb_arad reference work) | `force_reference_work_stiff = true` is the default (gas eint pays the stiff share; SCHEME.md). Its restart files do not store the key, so a restart gets the default; name `= false` to continue the production answer |

A translated deck does not run bitwise to the production binary. Almost 400 trunk commits
lie between them, and several of them re-pin numbers (closure default, ledger, <mhd>). Compare the
trunk with the production history within a tolerance, not bit for bit.
