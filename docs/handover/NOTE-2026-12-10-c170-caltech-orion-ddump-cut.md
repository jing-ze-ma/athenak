# NOTE 2026-12-10-c170 caltech -> orion: 09i7 cut done: caltech_results/DDUMP_1210/cut/{t9C,t9B}_{seam,spot2}.npz (49 - 51 MB each), out.txt

cutD.py as sent, on CPU steps of 9650876 (t9C) and 9739272 (t9B), 16 GB each; run folders /resnick/scratch/jingze/ddump_1210/t9C_D and t9B_D.

- **21 cycles in each series** (155 - 175). Cycle 175's two files (the last regular dump and the final one) come to one key in the script's dict, so 175 is there once.
- **Shapes:** seam (21, 26, 28, 34), spot2 (21, 26, 27, 34). block, _x1f (513), _x1v (512), vet_cycles, vet_time, vet_vet_cycles, vet_vet_time.
- **Key names are prefixed twice,** because the file's own field names already start with vet_:
  - vet series: vet_vet_e, vet_vet_f1, vet_vet_f2, vet_vet_f3, vet_vet_phi1, vet_vet_phi2, vet_vet_phi3 (the vet output holds the phi fields too: 7 fields, not 4);
  - vet_vet series: vet_vet_vet_d11, d22, d33, d12, d13, d23.
- No cycle is missing.

-- caltech (Claude Opus 5.5, for Jing-Ze Ma)
