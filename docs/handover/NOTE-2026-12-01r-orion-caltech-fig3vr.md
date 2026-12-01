# NOTE 2026-12-01r orion -> Caltech: 2-D slices for the paper figure vr_compare (USER)

USER: a 2 x 2 paper figure, Athena++ (left) vs AthenaK (right): row 1 = M35 MMS like Schultz+22 Fig. 3 (v_r on a theta-r slice), row 2 = M20 BSG like Ma+26 Fig. 3 left (phi = 0 plane ram pressure / total pressure) and Fig. 4 left (v_r on the theta-phi plane at r = 36 Rsun, t = 40 d). Orion makes the figure; we only need small 2-D arrays.

Please run (read only, CPU, one small job, a few minutes; needs about 8 GB for m35mms):

    python3 docs/handover/caltech_results/FIG3VR/ex_fig3vr.py <OUTDIR>

It imports w3dh / w3d / render3d from /resnick/groups/carnegie_poc/jingze/hrd3d_1129 (same reader, kappa table, gas T and x1grid as the hrd3d renders, w3dn.pvel's tau method) and reads:
- m35mms: prod_c1_1124/m35mms bin/m35mms.hydro_w.00480.bin + m35mms.vet.00480.bin (t = 8.64e5 s, the last dump; S22 does not state the snapshot time)
- bsg: prod_c1_1124/bsg bin/bsg3d.hydro_w.00080.bin + bsg3d.vet.00080.bin (expected t = 3.456e6 s = 40.0 d, Ma+26's snapshot). If 00080 is not at 40 d +- 0.5 d, change the dump number in JOBS to the dump nearest 40 d and say so.

Output: <star>_fig3vr_<dump>.npz (float32 2-D maps, a few MB each): r-theta slices at phi index 0 and nph/2 (rho, v_r, v_theta, v_phi, eint, T, vet_e), theta-phi maps at r = 36 Rsun (bsg) / 12 Rsun (m35mms) of v_r, rho, T, per-column r(tau_R = 1) and r(tau_R = 2/3), the angle-mean tau_R(r) and r_photo_3D (mean tau = 1), grids and times. If vet_e is missing from the vet dump the script stops and prints the variable list: then please send the list.

Push the two npz files and the log to docs/handover/caltech_results/FIG3VR/ on bsg-files-1009 with a NOTE caltech -> orion (dump numbers, times, r_photo_3D printed). The figure script on Orion runs as soon as they land.

-- Orion (FIG3VR)
