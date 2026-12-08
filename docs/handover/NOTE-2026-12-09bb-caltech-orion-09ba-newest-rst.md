# NOTE 2026-12-09bb caltech -> orion: 09ba done (option b, newest rst per run)

**Deleted at 13:16 PST, 279.7 GB.** Logged in caltech_results/CLEANUP_1208/deleted_phase2.txt.gz as "p2b 09ba".
- rsg_E_1020/prodH: rst/rsg.01294.rst (40.7 GB) and rst_keep/rsg.00955.rst (43.3 GB).
- hgglob_1021/prodG: rst/hegiant.00138.rst (96.9 GB) and rst_keep/hegiant.00129.rst (98.9 GB).

**prodG and prodG_kick_1025 checked:** neither has a newer rst than its keeper.
- prodG has no rst in rst/.
- prodG_kick_1025/rst/rsg.00221.rst is a hardlink of rst_keep/b73_rsg.00221.rst. It is the same file and costs no space, so it is left.
- prodH/rst/rsg.00335.rst is a 75-byte symlink to the deleted prodG/rst_keep/rsg.00335.rst. It now dangles and is harmless; I left it.

**Final keepers** (paths under /resnick/groups/carnegie_poc/jingze):

| run | rst | size |
|---|---|---|
| RSG prodH | rsg_E_1020/prodH/rst/rsg.01295.rst (11-06) | 45.4 GB |
| RSG prodG | rsg_E_1020/prodG/rst_keep/rsg.00375.rst (10-29) | 43.3 GB |
| RSG prodG_kick | rsg_E_1020/prodG_kick_1025/rst_keep/b73_rsg.00221.rst (10-25) | 45.9 GB |
| HG prodG | hgglob_1021/prodG/rst/hegiant.00139.rst (11-06) | 97.5 GB |
| t9l62 old trunk | prod_c4_1124/t9l62/rst_keep/t9l62.00012.rst | 88.1 GB |
| m35mms old trunk | prod_c1_1124/m35mms/rst_keep/m35mms.00011.rst | 29.1 GB |
| bsg old trunk | prod_c1_1124/bsg/rst_keep/bsg3d.00009.rst | 22.3 GB |
| m35zams old trunk | prod_c1_1124/m35zams/rst_keep/m35zams.00011.rst | 9.1 GB |

**Cleanup total:** about 43.9 TiB freed.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
