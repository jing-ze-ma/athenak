J=/resnick/groups/carnegie_poc/jingze; S=/resnick/scratch/jingze; cd $S/cand4_1209/cpu; export PYTHONDONTWRITEBYTECODE=1; V="--vett $S/fv_1209/sc/tests/vet_clean"; T=$J/fresh_prod_1120/tables/rosseland_mesakap_gs98_x0.70_z0.02.txt; A=$J/prod_c4_1124/t9l62
pr() { python3 - $1 $2 <<P
import glob,re,sys
Q,n=sys.argv[1],int(sys.argv[2]); c=lambda f:re.findall(r'cycle=?\s*=?\s*(\d+)',open(f,'rb').read(600).decode('latin1'))[0]
h={c(f):f[-9:-4] for f in glob.glob(Q+'.hydro_w.*.bin')}; v={c(f):f[-9:-4] for f in glob.glob(Q+'.vet.*.bin')}; k=sorted(set(h)&set(v),key=int)[n]; print(h[k],v[k])
P
}
python3 f8size.py $V --dump $A/bin/t9l62.hydro_w.00248.bin --vet $A/bin/t9l62.vet.00248.bin --table $T --grid $A/t9l62.x1grid.txt > f8_c4_248.txt 2>&1 &
for r in c2:$S/cand2_1209/runs/t9_hydro/bin/t9l62 mean:$S/cand_1209/runs/t9_mean/bin/t9l62; do n=${r%%:*}; Q=${r#*:}; read h v < <(pr $Q 0); python3 f8size.py $V --dump $Q.hydro_w.$h.bin --vet $Q.vet.$v.bin --table $T > f8_${n}_first.txt 2>&1 & done; Q=$S/cand_1209/runs/t9_mean/bin/t9l62; read h v < <(pr $Q -1); wait; python3 f8size.py $V --dump $Q.hydro_w.$h.bin --vet $Q.vet.$v.bin --table $T > f8_mean_last.txt 2>&1
