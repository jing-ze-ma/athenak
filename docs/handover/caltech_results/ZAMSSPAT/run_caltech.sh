#!/bin/bash
# NOTE 30w: zspat.py (orion 033f3d46b, unchanged copy) cut + ana, CPU only
source /resnick/groups/carnegie_poc/jingze/e1s_1014/pagework/env.sh; source /resnick/groups/carnegie_poc/jingze/vis3d/venv/bin/activate
export CUDA_VISIBLE_DEVICES='' OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
J=/resnick/groups/carnegie_poc/jingze; RD=$J/rsgE_page/vispy_4de8168d; O=$J/zspat_1130; cd $O
for x in m35zams:m35zams m35mms:m35mms bsg:bsg3d; do s=${x%%:*}; p=${x#*:}; echo "== $s $(date)"
  python zspat.py cut $O/$s.npz $RD vet 40 8 $J/prod_c1_1124/$s/bin/$p.hydro_w.*.bin
  sz=$(stat -c %s $O/$s.npz); echo "SIZE $s $sz"
  if [ $sz -gt 30000000 ]; then echo "RERUN16 $s"; python zspat.py cut $O/$s.npz $RD vet 40 16 $J/prod_c1_1124/$s/bin/$p.hydro_w.*.bin; echo "SIZE16 $s $(stat -c %s $O/$s.npz)"; fi
done
python zspat.py ana $O/m35zams.npz $O/m35mms.npz $O/bsg.npz > $O/ana.txt; echo "ANA rc $?"; echo ZDONE
