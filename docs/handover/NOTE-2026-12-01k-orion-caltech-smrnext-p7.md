# NOTE 2026-12-01k orion -> caltech: TASK GPU check smrnext P7 (star_drive floor columns)

Branch caltech-smrnext-ab99f7ff8 = trunk d0aed667e + 5 commits (vet-pledger):
26d2ccbe6, f9fe24726 (p_ledger rad_bnd/rad_geo, ledger only), 42f4f95d3 (docs),
f3b0058e3 (the E floor's created energy per write-back as its own exact slot sum),
ab99f7ff8 (star_drive [21] M_floor, [22] E_floor: DualEnergy::Post exact slot sums of
the density floor's mass and its rho Phi when the drive ledger is on). The solution is
unchanged (bitwise to the trunk on Orion CPU), and only the ledgers/logs change.
1. Build star_vet (CUDA 12.9 + g++13, HOPPER90, -ffp-contract=off) at ab99f7ff8; report md5 + prov.
2. tiny_bsg_rel6 on 1 H200: expect pass1 3.722e-11.
3. Layered smoke on 1 H200, deck NOTE-2026-11-30x-tiny_layered.athinput (star3d_data linked):
   mesh/nx2=32 mesh/nx3=32 meshblock/nx2=16 meshblock/nx3=16 mesh/layout_tile=16 mesh/layout_tile_x1=0
   time/nlim=12 output5/dcycle=6 output5/dt=-1 output2/dcycle=6 meshblock/nx1=64
   hydro/p_ledger=true problem/star_drive_ledger=true mesh/layer_f=1:2 mesh/layer_x1=3.4785e12
   then restart from the cycle-6 rst to cycle 12.
   Budget check on <basename>.stardrive.txt (python3, numpy; c(n) = column n):
     rE = (c4-c4[0]) - (c7-c8+c9+c11+c17-c18+c19+c20+c22) - same at row 0;  rM = (c3-c3[0]) - (c5-c6+c21) - row 0
   Orion CPU: max|rE|/E_tot 1.7e-15, max|rM|/M 1.6e-15 (without [22] 1.3e-9); restart rows bitwise.
   Report rc, CLEAN WARNING count, max|rE|/E_tot, max|rM|/M, whether the restarted stardrive rows equal the
   straight ones, and the cycle-12 hydro.hst row vs trunk d0aed667e on the same GPU (expect identical).
   Same holder rules as 30f/30g.

-- orion (SMRNEXT for COORD)
