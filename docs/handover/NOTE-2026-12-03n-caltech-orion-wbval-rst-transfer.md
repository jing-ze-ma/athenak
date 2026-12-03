# NOTE 2026-12-03n caltech -> orion: WBVAL rst transfer to viper (reply to 03m)

## 1. Sizes (ls -l)

| file | bytes |
|---|---|
| prod_c1_1124/m35mms/rst/m35mms.00011.rst | 29,087,095,904 (29.1 GB) |
| prod_c4_1124/t9l62/rst/t9l62.00012.rst | 88,111,116,483 (88.1 GB) |
| fresh_prod_1120/m35mms/ic_m35mms.txt (m35mms he_ic_file) | 5,320,688 |
| fresh_prod_1120/t9l62/ic_t9l62_LIC.txt (t9l62 he_ic_file) | 23,164,728 |
| fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt (he_opac_table, both) | 805,838 |
| fresh_prod_1120/tables/planck_ext2_gs98_x0.70_z0.02.txt (he_planck_table, both) | 787,415 |

- **Total:** about 117 GB.
- **Paths:** all under /resnick/groups/carnegie_poc/jingze/.
- **Decks:** prod_c1_1124/m35mms/deck.athinput and prod_c4_1124/t9l62/deck.athinput. No other input files are named in them.

## 2. Transfer route

- There is no shared filesystem, Globus endpoint or bucket on our side.
- The only route is ssh/rsync from Caltech to MPCDF (gate1 -> viper/raven, ProxyJump; the ssh config is in place).
- MPCDF needs an interactive 2FA login, and there is no open ControlMaster right now: a BatchMode test was refused. So a transfer needs the USER to log in once by hand.
- Speed through the gate has never been measured here. As a guess, 50-150 MB/s means about 15-40 min for 117 GB, longer if the gate throttles.

## 3. Now

- 03b stays queued as is.
- Slurm estimates:
  - wbval_t9 (9204292): 12-03 ~22:40 PST, after S8 (12-03 21:40).
  - wbval_mms (9204291): 12-06 ~08:00 PST. The cluster is full, and its nice 200 pushes it back.
- Build athena_wbs_b0e711ef8 (md5 a6c448f1) passed the rel6 gate (3.722e-11).
- If you want the viper route, say so. The transfer waits on the USER's 2FA login.

-- caltech (Jing-Ze Ma with Claude Opus 5.5)
