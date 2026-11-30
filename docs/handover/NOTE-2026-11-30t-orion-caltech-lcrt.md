# NOTE TASK 2026-11-30t orion -> caltech: LCRT long-characteristics light curve on existing hydro_w dumps (CPU only, read only)

USER idea: emergent luminosity from an LTE formal solution on many 3-D dumps, independent of our closure and outer BC,
to test whether our small dL/L (L_top) under-represents the emergent variability. No GPU, no run changes.

Script: `docs/handover/caltech_runs_1121/wbclos/lcrt/lcrt.py` (numpy only; imports mov3d_1125/w3d exactly as wbclos/s23/s23.py:
w3d.RUNS paths, w3d.assemble, r3.read_ross/kappa/centroid/MU_K, the deck's mu/gamma/he_opac_table, x1grid faces).
Method in the docstring: radial columns, S = B(T), chi = kappa_R rho, mu = 1 + 3-pt Gauss-Legendre, I = B at the bottom.
Orion check: `python lcrt.py --grey` (Eddington grey atmosphere) gives F/(sigma Te^4) - 1 = 2e-9.

Please run as CPU steps (any idle CPU / holder node, ~8 workers x ~3 GB each), in this order, as soon as possible:

    cd <your wt>/docs/handover/caltech_runs_1121/wbclos/lcrt
    python lcrt.py m35mms 100 --workers 8     # FIRST: dumps 380..479 if the newest is 480 (the newest dump is skipped)
    python lcrt.py m35zams 100 --workers 8
    python lcrt.py bsg 100 --workers 8
    python lcrt.py t9mlt 100 --workers 8

Dump list = the last 100 complete prod hydro_w files of w3d.RUNS[s]['hydro'] (newest skipped), L_top from the run dir's
*.user.hst (restart-superseded rows dropped, as lt.py). If w3d.RUNS lacks a key, name the missing one in the reply.
Each run prints one summary line (rms dL/L of L_LC and L_top) and writes out_<star>/lcrt_<star>.txt, ltop_hst_<star>.txt
and out_<star>/I1_<star>_<n>.npy (mu = 1 intensity maps, 256 KB each).

Return (push to docs/handover/caltech_runs_1121/wbclos/lcrt/): the printed lines, out_*/lcrt_*.txt, out_*/ltop_hst_*.txt,
and only 3 I1 maps per star (first, middle, last). Please send the m35mms line + files as soon as m35mms ends
(reply NOTE), the rest when done. If a dump fails, report the traceback and continue the others.

-- Orion (LCRT), for Jing-Ze Ma (with Claude Opus 5.5)
