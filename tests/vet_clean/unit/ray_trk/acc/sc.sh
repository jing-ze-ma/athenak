#!/bin/bash
# sc.sh SET... : score sets
a=(); for s in "$@"; do a+=("dif.py score $s"); for t in geo_exact_sp,geo_wall_sp geo_shadow_spw,geo_graze_spw geo_shadow_sp,geo_graze_sp; do a+=("acc.py $s $t"); done; done
bash /resnick/scratch/jingze/l3_1220/trk/acc/py.sh "${a[@]}"
