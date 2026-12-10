J=/resnick/groups/carnegie_poc/jingze; S=/resnick/scratch/jingze; cd $S/cand4_1209/cpu; export PYTHONDONTWRITEBYTECODE=1; V="--vett $S/fv_1209/sc/tests/vet_clean"; T=$J/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt; TB=$J/fresh_prod_1120/bsg/rosseland_mesakap_gs98_x0.70_z0.008.txt
f() { o=$1 p=$2 h=$3 v=$4 t=$5 g=$6; python3 f8size.py $V --dump $p.hydro_w.$h.bin --vet $p.vet.$v.bin --table $t ${g:+--grid $g} > f8_$o.txt 2>&1; }
A=$J/prod_c4_1124/t9l62; f t9_1p8 $A/bin/t9l62 00166 00166 $T $A/t9l62.x1grid.txt &
Q=$S/cand2_1209/runs/t9_hydro/bin/t9l62; python3 - <<P > t9pair.txt
import glob,re
c=lambda f:re.findall(r'cycle=?\s*=?\s*(\d+)',open(f,'rb').read(600).decode('latin1'))[0]
h={c(f):f[-9:-4] for f in glob.glob('$Q.hydro_w.*.bin')}; v={c(f):f[-9:-4] for f in glob.glob('$Q.vet.*.bin')}; k=sorted(set(h)&set(v),key=int)[-1]; print(h[k],v[k],k)
P
read h v k < t9pair.txt; f t9_2p87 $Q $h $v $T & wait
B=$J/prod_c1_1124/bsg; f bsg $B/bin/bsg3d 00114 00114 $TB $B/bsg3d.x1grid.txt & Z=$J/prod_c1_1124/m35zams; f m35zams $Z/bin/m35zams 00480 00480 $T $Z/m35zams.x1grid.txt & wait
