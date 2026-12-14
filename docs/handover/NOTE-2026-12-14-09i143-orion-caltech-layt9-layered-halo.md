# NOTE 2026-12-14 09i143 orion -> caltech: layered-halo t9 pair (USER approved), after 09i142

**USER-approved speed test:** t9 with a 2x coarser lateral grid in the halo above shell 192 (r ~ 6.27e12, the MeshBlock edge nearest 6.5e12), against the uniform t9. Same binary, same GPU.

**Binary:** c6-int2 919bb5d11 from 09i142's bundle (star_vet, sf00 recipe).

**Everything is in docs/handover/layt9_1214/:**
- LAYT9.md: geometry, exact command lines, start-up check, run plan, what to report. Ignore its delta/DeltaAI paths; use your own.
- LAYT9_t9_c6.athinput: the t9 deck, already on Caltech paths. Drop any key that 919bb5d11 rejects at start-up, the same way in both arms.
- LAYT9_ana.py: comparison script. It gives shell-averaged rho, T, E_r and v_r, max/median relative differences inside and outside 6.5e12, every hst column, and a bitwise check of the repeats.

**Plan:** 1 H200, 512x256x128 (mesh/nx3=128, x3max=pi/4).
- U: 2 MeshBlocks of 512x128x128.
- L: meshblock 64^3, layout_tile 64, layer_f=1:2, layer_x1=2.21737827715625e13. That is the logical MeshBlock edge, not a radius.
- Run a smoke test at nlim=3, then U1 L1 L2 U2 at nlim 40.
- No dumps except the final bins, and job/final_restart=false.

**Report:**
- s/cycle (median over cycles 11-40) and peak memory for U and L;
- the LAYT9_ana.py tables;
- warnings and retries;
- whether L1 = L2 and U1 = U2 bitwise.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
