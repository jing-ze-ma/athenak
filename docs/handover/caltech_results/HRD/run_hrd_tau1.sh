#!/bin/bash
# NOTE 30h: t9mlt p1 for the 27b2 window, HRD at tau 1 + 2/3 reproduction + L assert, t9mlt current last 5 d
unset PYTHONPATH PYTHONHOME; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=''
PY=/resnick/groups/carnegie_poc/jingze/palette_1125/venv_pal/bin/python; HR=/resnick/groups/carnegie_poc/jingze/wt_bsgnote1101/docs/handover/caltech_results/HRD
cd /resnick/groups/carnegie_poc/jingze/docfig_1125 && $PY p1.py t9mlt 130-199 3 > /dev/null
cd $HR && $PY hrd.py 23 > /dev/null && $PY hrd.py 1 > /dev/null
$PY - <<'P'
import csv
r = lambda f: {x['star']: x for x in csv.DictReader(open(f))}
old = r('/resnick/groups/carnegie_poc/jingze/wt_bsgnote1101/docs/handover/caltech_results/HRD/hrd_table_tau23.csv'); chk = r('/resnick/groups/carnegie_poc/jingze/docfig_1125/hrd_table_tau23_check.csv'); new = r('/resnick/groups/carnegie_poc/jingze/wt_bsgnote1101/docs/handover/caltech_results/HRD/hrd_table.csv')
for s in old:
    assert all(abs(float(old[s][k]) - float(chk[s][k])) <= 1e-9*max(1, abs(float(old[s][k]))) for k in old[s] if k not in ('star', 'last_hst')), ('2/3 reproduction', s, [(k, old[s][k], chk[s][k]) for k in old[s] if k not in ('star',) and old[s][k] != chk[s][k]])
    Lk = [k for k in old[s] if k.startswith(('L_', 'logL', 'Omega', 'fourpi', 'last_hst', 't0', 't1', 'ndumps'))]
    Lk = [k for k in Lk if k != 'last_hst']   # last_hst = end of the hst file (t9mlt has run on since 27b2), not a window value
    assert all(old[s][k] == new[s][k] for k in Lk), ('L columns', s, [(k, old[s][k], new[s][k]) for k in Lk if old[s][k] != new[s][k]])
    print('HRD %s T_eff %.0f +- %.0f -> %.0f +- %.0f K; TLR %.0f -> %.0f; R_ph %.4f -> %.4f R_sun; ratio_T %.4f -> %.4f; ndumps %s; L columns identical (%d checked)' % (s, float(old[s]['T_mean']), float(old[s]['T_sd']), float(new[s]['T_mean']), float(new[s]['T_sd']), float(old[s]['TLR_mean']), float(new[s]['TLR_mean']), float(old[s]['R_mean']), float(new[s]['R_mean']), float(old[s]['ratio_T']), float(new[s]['ratio_T']), new[s]['ndumps'], len(Lk)))
print('HRD 2/3 reproduction exact; L assert passed')
P
cd /resnick/groups/carnegie_poc/jingze/wt_bsgnote1101/docs/handover/caltech_results/HRD
T9LAST=1 OUTF=/resnick/groups/carnegie_poc/jingze/docfig_1125/hrd_t9last_tau23.csv $PY hrd.py 23 | grep '^t9mlt' | cut -c1-400
T9LAST=1 OUTF=/resnick/groups/carnegie_poc/jingze/docfig_1125/hrd_t9last_tau1.csv $PY hrd.py 1 | grep '^t9mlt' | cut -c1-400
echo POST2DONE
