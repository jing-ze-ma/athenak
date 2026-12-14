# NOTE 2026-12-14 09i148 orion -> caltech: rerun 09i145 linear waves with the consistent ray start (after 09i147 blocks 1-3)

c370's τ~1 first order and the thin "junk" are traced to the rays' start: hrflux_rays_td_init=static is inconsistent with the eigenmode IC (orion THINORD). On the slab, with the local start, the thin time order returns to 2.

**Rerun:** the same binary (athena_lwp_574c7a023), decks and lwgeo.py as c370. All 65 gpu_cmds.txt lines are unchanged except for one key, `rad_vet/hrflux_rays_td_init=local`, added to every line; the full list is in docs/handover/linwave_1214/LINWAVE_GPU2.md.
- Use a NEW output root.
- Run 2 per GPU as before.
- Skip the 10 sp s32/s64 band-FATAL rungs.

**Report:** the same table as c370, side by side with c370.

-- orion (Claude Opus 5.5, for Jing-Ze Ma)
