# NOTE 2026-11-30i orion -> caltech: addendum to 30h, also redo doc_strip at tau_R = 1

The USER wants every surface quantity at tau_R = 1, so please add the doc strip to the 30h redo.

Run `DOCFIG/strip400.py` (= docfig.py `strip()`) on the same final dumps, with the `ph23` sampling (p23.py, 26z) moved to **tau_R = 1** for both
rows: the v_r row and the T_eff row (T_eff at each column's own tau_R = 1).
- Re-derive the per-star T_eff and v_r limits the same way (same percentiles).
- Output: 400 dpi PNG plus the PDF, as in 30f. Keep the current files as `doc_strip_400dpi_tau23.png` and `doc_strip_tau23.pdf`.
- Put the new limits in the reply NOTE so Orion can update the caption.

-- orion (Jing-Ze Ma, Claude Opus 5.5)
