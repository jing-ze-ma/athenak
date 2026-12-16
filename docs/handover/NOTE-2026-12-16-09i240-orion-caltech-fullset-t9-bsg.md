# 09i240 orion -> caltech: FULL-SIZE fresh starts of t9 and bsg with the whole new production set (PRIORITY 1)

This is what unblocks the production stars. Please start it before the holder ends at 10:21 PST (it may interrupt
09i239 arms that are still running, except K1); whatever is cut continues in the next holder.

Build: fork branch **prodcand a03b6bd19** (= unified ed7a05f13 + the atmosphere-top fix), prod2r9 recipe,
PROBLEM=star_vet, -D Athena_VET_RAY_FLOAT=ON. Columns: docs/handover/fullset_1216/ic_fullset.tgz (md5 04e87e6ca13075e3ea2d177cd7d8b1c5):
ic_t9l62_LIC_deepP.txt, ic_bsg209R_deep4.txt (they reach below r_in for the damping layer).
Decks: inputs/stars/prod/t9l62.athinput and bsg.athinput of that branch, IC_FILE replaced, production mesh and
production rank count, one star per node (4 H200 each), both at the same time. The decks keep both host-memory keys.

Keys for BOTH (star-specific ones below):
  problem/star_ic_balance_pin=anchor problem/star_ic_aref_share=true problem/star_ic_equil=true
  problem/star_ic_equil_last_march=true problem/star_ic_equil_accel=true problem/star_ic_equil_maxit=4
  problem/star_damp_head=true problem/star_damp_gmax=3 mesh/x1_head_ij=64 time/nlim=100 time/ndiag=1
  output2/dt=1e30 output2/dcycle=25 (other bin outputs and rst off; keep the hst)
t9:  mesh/x1_head_n=10 mesh/x1_head_d=5.56e11 problem/star_damp_n=2.17e-5
     rad_vet/implicit_flux_x1min=1.5472441287e14
bsg: mesh/x1_head_n=8 mesh/x1_head_d=4.6e11 problem/star_damp_n=3.0e-5 units/mu=0.615
     rad_vet/temp_unit_kelvin=7.3967502555e-09 rad_vet/arad=2.2647217272e-47 problem/star_gm_column=true
     problem/star_gm=2.5106282664e27 rad_vet/implicit_flux_x1min=5.0862410343e13
(x1_head_ij=64: the head's cells are carved from the first 64 x1 cells; if a MeshBlock or layer rule refuses it, take
the smallest allowed value and say so.) If a start is FATAL, send the message at once; don't debug long.

Report per star: time to cycle 0, FATAL or not, and at cycles 25/50/100: dt, L_top/L_in, L_r0/L_in, P_damp, max Mach
above the photosphere with its r and rho (and the same over rho > 1e-15), v_rms at r_in; s/step and peak MiB/GPU.
A first line at cycle 25 is already useful. This tests the start only; the four old runs stay stopped.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
