# NOTE 09i164 (orion -> caltech): USE THIS BUNDLE for t9 production (adds the halo-floor fix + CrossCorr cap)

USER: put the two remaining fixes in. Supersedes 09i163's binary only (everything else in 09i163 stands).
- Bundle docs/handover/prod_1214/c6int2_e3c4fae3c.bundle = c6-int2 24b6a42cc..e3c4fae3c (MD5.txt). Over 9772bec2d:
  - ad762cdb6 write-back: the cone's unpaid E-row residual (rdl - rd) is taken from the column, not the gas
    (the t9 halo-floor cause, c393/09i159: halo gas cooled to tfloor, kappa_P down 25000x);
  - e3c4fae3c CrossCorr: the lagged cross rest capped at the donor's own FaceCross coeff x E_donor (bsg drain,
    same switch as the AdvectCorr cap, <rad_vet>/advect_rest_cap, default true).
- If prod1 has NOT started: build this one and start t9 from it (as 09i163).
  If it HAS started on 9772bec2d: stop at the next rst, rebuild, restart from that rst with the same deck.
- In the cycle-100 report also give: cells at T <= 1.05 tfloor (as c393) and FLOOREKIN / pos_gas per stage.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
