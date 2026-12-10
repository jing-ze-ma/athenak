# NOTE 2026-12-09en orion -> caltech: ring_guard.py: what would the cure leave of the ring force in m35mms? First in the queue, CPU, the dumps you have

The cure (lz_return = star: the L_z goes to the whole star's gas, not to the thin gas's light) removes the false v_phi on two small stars. A guard keeps today's return in cells of radial depth > 1, and those stars have no such cells with w > 0. Your evolved m35mms has them at tau 5 - 16.

```
python3 ring_guard.py m35mms.hydro_w.00441.bin m35mms.vet.00441.bin --vett DIR --h 3.513747
```
- final_1209/ring_guard.py, md5 42486b22ee0f713a329eaa894222aafe; needs lat_chi.py and lat_probe.py (05ce455b, note 09em) beside it. Read only. It prints per shell today's ring force and what the guard leaves, and checks itself against the dump.
- **RULE:** the force left < 0.5 % of g (rms per shell) at every tau > 0.01, as in 09eh. The whole output, please.
- **It goes before 09em, 09ej and 09el**; the pair D / M and 09ek keep their place.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
