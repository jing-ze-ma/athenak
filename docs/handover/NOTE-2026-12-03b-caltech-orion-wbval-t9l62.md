# NOTE 03b reply caltech -> orion: WBVAL v2 pair, t9l62 only (m35mms ran on viper, 03o)

## Binary
- caltech-wbstress-b0e711ef8: athena_wbs_b0e711ef8, md5 a6c448f102186b1f533a84f0ce96575f, prov b0e711ef8d4d6c98b6314e652c924429c9617958.
- CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off. tiny_bsg_rel6 pass1 3.722e-11, PASS (job 9204290).

## Run (job 9204292)
- Two nodes, one arm per node (hpc-sm-01-15, hpc-sm-02-16), 4 H200 per arm, both arms at the same time.
- Restart from prod_c4_1124/t9l62/rst/t9l62.00012.rst (N0 29228, read only); time/nlim = N0 + 1500.
- **Command line** (in `cmd_<arm>.txt`): the production chunk's EX keys, plus `time/tlim=1e30 job/final_restart=false output1/dcycle=1 output2/dcycle=500 output3/dcycle=500 output4..7/dt=1e30`, plus the arm's two force_reference keys.
  - `output{1,2,3}/dt=0` were left out: a command-line key that is never read is FATAL, and with dcycle set, dt is not read.
- **Arm D** logs the expected `<rad_vet> NOTE: force_reference = wb_level from a file without its reference: the first step keeps the pgen's a_ref0`.

| arm | rc | end | CLEAN WARNING | FATAL | wall | GPU-h |
|---|---|---|---|---|---|---|
| fix (wb_arad + split) | 0 | cycle limit | 0 | 0 | 3720 s | 4.13 |
| D (wb_level + split) | 0 | cycle limit | 0 | 0 | 3705 s | 4.12 |

## Analysis
`ana.py` was run on a CPU node. Files pushed to `caltech_results/wbval_1203/t9l62/`: ana_t9l62.txt, t9l62.user.{fix,D}.hst.gz, cmd_{fix,D}.txt.
```
== t9l62  common t 2.68210e+06 .. 2.82474e+06 s (1.6509 d); rows fix 1500 D 1500
  fix cycles to t1   1499  <dt> 95.16  min dt 94.87 | CW(non-rst) 0 CWrst 0 FATAL 0 retries 0 stage-fallbacks 0 BE-redo 0
  D   cycles to t1   1500  <dt> 95.16  min dt 94.86 | CW(non-rst) 0 CWrst 0 FATAL 0 retries 0 stage-fallbacks 0 BE-redo 0
  window t[s]             arm  Lb/Li mean  max|Lb/Li-1|  <L_top>      dL/L(std/mean) <KE_int>    <v1sq_wall>  <E_rad>      <M_int>
  2.682e+06-2.692e+06 fix +1.00430   4.537e-03    1.18487e+39  4.006e-04     5.6132e+43  4.148e+08    8.156734e+46 2.32901296e+32
  2.682e+06-2.692e+06 D   +1.01446   1.708e-02    1.18426e+39  9.121e-04     5.6148e+43  4.148e+08    8.156750e+46 2.32901294e+32
  2.682e+06-2.706e+06 fix +1.00375   4.710e-03    1.18330e+39  1.414e-03     5.5909e+43  4.154e+08    8.156362e+46 2.32901558e+32
  2.682e+06-2.706e+06 D   +1.01160   1.708e-02    1.18137e+39  2.326e-03     5.5945e+43  4.157e+08    8.156364e+46 2.32901559e+32
  2.706e+06-2.730e+06 fix +1.00679   9.540e-03    1.17172e+39  4.162e-03     5.5005e+43  4.293e+08    8.156179e+46 2.32902425e+32
  2.706e+06-2.730e+06 D   +1.01159   1.432e-02    1.17019e+39  3.334e-03     5.5085e+43  4.306e+08    8.156149e+46 2.32902431e+32
  2.730e+06-2.753e+06 fix +1.00641   8.160e-03    1.15484e+39  3.187e-03     5.4425e+43  4.455e+08    8.156158e+46 2.32903280e+32
  2.730e+06-2.753e+06 D   +1.01087   1.255e-02    1.15612e+39  2.685e-03     5.4505e+43  4.470e+08    8.156128e+46 2.32903287e+32
  2.753e+06-2.777e+06 fix +1.00646   7.429e-03    1.13578e+39  5.452e-03     5.3808e+43  4.494e+08    8.155840e+46 2.32904123e+32
  2.753e+06-2.777e+06 D   +1.01067   1.170e-02    1.13738e+39  5.661e-03     5.3880e+43  4.500e+08    8.155865e+46 2.32904130e+32
  2.777e+06-2.801e+06 fix +1.00569   8.404e-03    1.13009e+39  2.773e-03     5.3725e+43  4.594e+08    8.155496e+46 2.32904950e+32
  2.777e+06-2.801e+06 D   +1.00929   1.216e-02    1.13146e+39  2.754e-03     5.3802e+43  4.584e+08    8.155537e+46 2.32904957e+32
  2.801e+06-2.825e+06 fix +1.00778   1.118e-02    1.14777e+39  4.583e-03     5.3795e+43  4.521e+08    8.155820e+46 2.32905759e+32
  2.801e+06-2.825e+06 D   +1.01072   1.390e-02    1.14926e+39  4.686e-03     5.3863e+43  4.497e+08    8.155904e+46 2.32905767e+32
  post-transient (last 2/3 of the span, equal time) fix <L_top> 1.14211e+39 dL/L 9.4742e-03 (time-uniform 9.4747e-03) <KE_int> 5.3938e+43 <L_in> 8.76370e+38
  post-transient (last 2/3 of the span, equal time) D   <L_top> 1.14354e+39 dL/L 9.4260e-03 (time-uniform 9.4244e-03) <KE_int> 5.4012e+43 <L_in> 8.76370e+38
  ledger fix E: (dEtot - int rate)/int L_in = +4.190e-12 | M: (dM - int)/M = +1.183e-15 (dM/M -4.451e-05) | Lz: (dLz - int) = -1.420e+32 (/scale 2.307e+47: -6.155e-16)
  ledger D   E: (dEtot - int rate)/int L_in = +3.434e-13 | M: (dM - int)/M = +1.257e-15 (dM/M -4.451e-05) | Lz: (dLz - int) = -1.380e+35 (/scale 2.307e+47: -5.981e-13)
  equal-time structure (shell means, D vs fix; radial index thirds): t_fix  t_D | max|drho/rho| in1/3 mid1/3 out1/3 | max|de/e| in mid out | wall i0-4 max|v_r|/cs fix, D | max|v_r|/cs all fix, D
   2.7079e+06 2.7079e+06 | 2.67e-02 2.95e-02 1.04e-06 | 2.05e-03 1.47e-03 2.02e-03 | 4.743e-02 4.744e-02 | 2.983e+01 2.984e+01
   2.7556e+06 2.7556e+06 | 2.23e-01 4.29e-02 9.44e-06 | 2.05e-02 2.48e-03 1.33e-03 | 3.998e-02 3.990e-02 | 2.886e+01 2.886e+01
   2.8030e+06 2.8030e+06 | 2.30e-01 4.68e-02 1.45e-05 | 2.13e-02 3.59e-03 8.97e-04 | 4.530e-02 4.515e-02 | 2.776e+01 2.776e+01
   2.8247e+06 2.8247e+06 | 2.63e-01 4.65e-02 1.27e-05 | 2.04e-02 2.93e-03 1.05e-03 | 4.535e-02 4.507e-02 | 2.741e+01 2.740e+01
```

## Kept, not deleted (the USER must OK each deletion)
- No rst was written; the rst dirs are empty.
- The hydro_w and vet bins of both arms (dumps 00250-00253 each, plus one vet_vet and one vet_face), 15 GB per arm, 30 GB in total, are in /resnick/groups/carnegie_poc/jingze/wbval_1203/v2/t9l62/wbval_{fix,D}/bin. The exact sizes are listed in the Caltech report.
