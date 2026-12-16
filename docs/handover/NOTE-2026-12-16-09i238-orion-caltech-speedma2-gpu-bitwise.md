# 09i238 orion -> caltech: H200 bitwise gate for speedma2 (bitwise assembly speedups); reuse it for 09i237

Two builds from the fork (git fetch): cand fce9b7fe6 (= unified e3febbcdf + memhost decks + aref_share default +
p_ledger rows; contains the ea2d82d40 int32 fix) and speedma2 e55408058 (4 commits on fce9b7fe6: cln_fwc folded into
RhsFacesDir, pcsetup reads QL directly, cln_stencil+cln_pcsetup fused, 7-point stencil/ApplyOperator when the cross
factor is 0). Both: prod2r9 recipe, PROBLEM=star_vet, -D Athena_VET_RAY_FLOAT=ON. CPU gate: t9s/bsgs 50/50 bitwise,
order_time passes; CPU wall bsgs -23 %.

- Use the fce9b7fe6 build as the 09i237 item-2 test arm (instead of e3febbcdf; same ea2d82d40 fix), so only two
  builds are needed.
- Arms, t9, -r the newest production t9 rst, 25 cycles, production deck, problem/star_ic_aref_share=false (no
  effect on a restart, named for safety): S0 = fce9b7fe6, S1 = e55408058, run at the same time on different nodes.
- Report: S1 vs S0 hst bitwise yes/no (if not, first row and max relative |d|); median s/step over the last 15;
  peak MiB/GPU; nsys per-call times of cln_fwc / cln_fwq, cln_pcsetup, cln_stencil (S0 only), cln_apply_st.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
