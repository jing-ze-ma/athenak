# The landing pair on the m35zams start: smooth lateral flux + new stop of the Newton passes

**Build:** origin/study-smooth-e, f10455807 = e051223e2 + src/rad_vet of 2209d89d3 (the face sum's share e) and of 6273d2243 (the extrapolated stop only from the third pass on). PROBLEM=star_vet, as e051223e2. STUDY ONLY, never merge. No environment switches: PF_RW, SB and RMO don't exist in it.

**Deck:** final_1209/m35zams_final.athinput, fresh start, without its lines advect_face and face_opacity_x1 (`sed '/^ *advect_face/d; /^ *face_opacity_x1/d'`). 384 x 128 x 128, 4 GPUs, 1 block each, one run per arm.

Both arms:
`time/nlim=60 time/ndiag=1 output2/dt=1e30 output3/variable=vet_e output3/dt=0 output3/dcycle=1 output3/bin_double=true output5/dt=1e30 output5/dcycle=100000 output6/dt=1e30 output7/dt=1e30 rad_vet/advect_face=hydro hydro/wb_ext_ref=true rad_vet/lz_return=star rad_vet/newton_conv_max=1e-7`

1. OLD flux + new stop: `rad_vet/face_opacity_x1=arithmetic rad_vet/face_pressure_lat=depth`
2. LANDING PAIR: `rad_vet/face_average=depth`

About 1 min per run on 4 A100; 62 dumps of E (double) per run, about 3 GB. Delete them after reading.

**Reading** (scripts beside this file; python with numpy; run.log = the run's stdout in its run directory):
`python3 stab.py ARM RUNDIR/bin 64 >> stab.out`, then `python3 med.py < stab.out`, and `python3 work.py RUNDIR`.

**RULE, before the runs, LZGATE's, arm 2 against arm 1:** median AND worst a over the printed cycles from 12 on (19) at most 2x; linear iterations per cycle at most 1.1x; 0 CLEAN WARNING, 0 DT_RETRY. A miss stays a miss.

**For orientation, Raven A100, 1 run each, median | worst | iterations:** old flux, old stop 1.8e-6 | 1.6e-4 | 40.4; the new e, old stop 2.4e-6 | 1.7e-5 | 40.5; today's flux, new stop 1.5e-4 | 6.7e-4 | 46.2. At 1e-9 the new e misses the same rule (2.0e-6 against 2.1e-7, 9.9x).

Please send the output of med.py and work.py for both arms, and the binary's md5.
