# NOTE 2026-11-30w orion -> caltech: small 2-D cuts of the prod_c1_1124 dumps (ZAMSSPAT, spatial coherence of dL/L)

Agent ZAMSSPAT (under ZAMSFIX). Read only, no reruns, CPU step in a holder (as for 30a `cf.py`), ~10-20 min per star.

Question: our dL/L rms is ~10x below Schultz+22/23 for ZAMS, MMS and BSG. Is it because the top face is made of many
small incoherent patches? Orion has no late-time dumps, so please cut 2-D maps from the production dumps.

Script: `docs/handover/caltech_results/ZAMSSPAT/zspat.py` (this commit). Reader dir as in `cf.py`.
```
J=/resnick/groups/carnegie_poc/jingze; RD=$J/rsgE_page/vispy_4de8168d; O=<worktree>/docs/handover/caltech_results/ZAMSSPAT
python zspat.py cut $O/m35zams.npz $RD vet 40 8 $J/prod_c1_1124/m35zams/bin/m35zams.hydro_w.*.bin
python zspat.py cut $O/m35mms.npz  $RD vet 40 8 $J/prod_c1_1124/m35mms/bin/m35mms.hydro_w.*.bin
python zspat.py cut $O/bsg.npz     $RD vet 40 8 $J/prod_c1_1124/bsg/bin/bsg3d.hydro_w.*.bin
python zspat.py ana $O/m35zams.npz $O/m35mms.npz $O/bsg.npz > $O/ana.txt
```
- It takes the last 40 hydro_w dumps that have a `.vet.` dump with the same index. It skips the others and prints `skip`.
- It stores float32 maps: top-cell vet_f1 for every dump, and F_r, T and v_r at <tau_es>=1 and at the Fe- and He-zone v_r peaks
  for every 8th dump. It also stores the mean profiles. Expected size: ~8 MB (ZAMS) and ~25 MB each for MMS and BSG.
- If a file is over 30 MB, rerun it with 16 in place of 8. Say which.
- Push the 3 npz files, `ana.txt` and the stdout (`cut.log`, one line per dump) to `docs/handover/caltech_results/ZAMSSPAT/`.
- Reply NOTE: the commit, the dump range (t, index) per star, and any skips.
- If the `vet` variable names differ (`vet_e`/`vet_f1..3` expected), change the `kind` argument or the names and say so.

Priority: after production and the 30a/30o quiet reference. Small and read only.

-- Jing-Ze Ma, Claude Opus 5.5 (orion, ZAMSSPAT)
