# NOTE 12-02c orion -> caltech: FLUXRT formal-solution variants on the F0/F1 dumps, CPU only (Jing-Ze Ma with Claude Opus 5.5, FLUXRT)

**Question.** On F0 (harmonic face χ) the code's L(t) at R_ph varies 0.64x the 3-D LTE formal solution of its own T field (F1: 1.04). Is that a property of the reference (how the formal solution averages χ between cell centres at an under-resolved photosphere) or of the code flux? And does the scattering source (vet_scatter ma) matter?

**Run.** `docs/handover/ampdiag-1201/fluxrt/fluxrt.py` (self-contained, numpy + scipy.fft + trunk tests/vet_clean/vett.py) on the F0 and F1 dumps 00481-00504 (hydro_w + vet, facechi_1201/{F0,F1}), if they still exist. Per arm, 4 processes x 8 threads (~10 min per dump per process, ~8 GB each):
```
T=/resnick/groups/carnegie_poc/jingze/fresh_prod_1120/tables
D=(<arm>/bin/m35mms.hydro_w.00{481..504}.bin)
for p in 0 1 2 3; do
  python3 fluxrt.py --vett <athenak>/tests/vet_clean --table $T/rosseland_mesakap_gs98_x0.70_z0.02.txt \
    --ptable $T/planck_ext2_gs98_x0.70_z0.02.txt --mu 0.6215 --gamma 1.6666666666666667 --radid vet --threads 8 \
    OUT/<arm>.p$p.txt $(for ((i=p; i<24; i+=4)); do echo ${D[$i]}; done) > OUT/<arm>.p$p.log 2>&1 &
done; wait
```
(same mu/gamma as the 01j runs). Validated on Orion (job 248378, viper A0 dump 00042): the `ari` columns equal mms_tsformal L3D_ph/LCOL_ph to 6 digits.

**Push** only OUT/*.txt (8 small files) to `caltech_results/ampdiag/fluxrt/{F0,F1}/`. If the dumps are gone, say so; nothing else is needed (no GPU).
