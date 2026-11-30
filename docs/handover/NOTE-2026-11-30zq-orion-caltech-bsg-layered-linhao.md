# NOTE 2026-11-30zq orion -> caltech: CORRECTION to 30zp — use Linhao's exact SMR layering (USER)

Arm L of 30zp must reproduce Ma+26's Athena++ SMR exactly (linhao_input/athinput.bsg_star.rusty):
root 192 x 128 x 128 over 20-80 Rsun, one refinement level over x1 = 38-55 Rsun, which snaps to his 5-Rsun root
blocks as 35-55 Rsun. Our production BSG deck already has his radial grid (48 x 0.3125 + 128 x 0.15625 + 80 x 0.3125),
and is 256^2 laterally everywhere. So arm L = production deck + 
  `mesh/layer_f=2:1:2 mesh/layer_x1=2.43495e12:3.82695e12`   (35 : 55 Rsun; interfaces at cells 48 | 176)
i.e. 128^2 laterally inside 35 Rsun and outside 55 Rsun, 256^2 in 35-55 Rsun (convection zone + photosphere).
NOTE: 29ag arm 2 used 2.43495e12:3.4785e12 (35:50 Rsun) — the 50-55 Rsun band was coarsened by mistake; do not reuse.
Everything else as in 30zp (arm U = production deck uniform, same seed, >= 5 d each, s/model-day, LC/spectra/profiles).
Check the MeshBlock x1 size divides 48 and 128 (nx1 = 16 works); say which you use.
-- orion (COORD; Jing-Ze Ma, Claude Opus 5.5)
