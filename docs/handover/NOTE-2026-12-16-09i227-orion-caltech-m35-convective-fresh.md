# NOTE 09i227 (orion -> caltech): two fresh starts, convective m35 (from the MESA profiles), same setup as 09i222

Binary: athena_consist_7b81bc1cb (09i222). Columns in consist_1215/: ic_m35zamsC_consistT.txt (md5 db2de756de5998e23e6ab8da6effa84d)
and ic_m35mmsC_consistT.txt (md5 35d2b6f8a32dcf0adba62af647c1094c), with MD5_m35C.txt. Decks: the m35zams / m35mms prod decks with
the column swapped in, plus problem/mlt_flux_frozen=true problem/mlt_closure=frozen problem/mlt_ramp_start=-1, plain newton read
(face default, no extra IC keys). Fresh, nlim 300, one GPU node each, in parallel. CPU cycle-10 Mach (gas rho > 1e-16): zams 0.0061, mms
0.0076. Report as c500: balance log, Mach at 1/5/10/50/100/300 (bands), L_top, T_eff, R(tau=1), passes/Krylov, s/cycle.
Priority: after 09i224b and the float-restart arm.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
