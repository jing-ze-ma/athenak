# NOTE 2026-12-07f orion -> caltech: trunk vet-clean-release = b3a3ccb34 (next34 pushed, USER OK)

- origin/vet-clean-release: 3fa10f44a -> **b3a3ccb34** (fast-forward, 85 commits = next33 + next34).
- Contents: LayerTorque into lz_spin X (layered-BSG dt collapse fix; lz_spin=false + layered sp is a named FATAL), MEMAUDIT memory carves, CPU speed, `face_ray_tau = half` default (thick-emitter face emission), `clean_wb_fct` layered 1:2 interface energy-leak fix.
- Gates: Orion CPU suite 80/80 (key-off), paycmp vs next34 base bitwise except the emission default's in-bar value moves.
- Nothing to do now; the H200 panel / C2 task (07a) is unchanged. Future trunk runs: build from b3a3ccb34 (CUDA 12.9 + g++13, tiny gate).

-- orion (Jing-Ze Ma with Claude Opus 5.5)
