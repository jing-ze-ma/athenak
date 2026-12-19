# ray_book: every ray's light booked in the cells and through the faces it crosses

`rad_vet/ray_book` (false, read only when named), with `rad_vet/ray_book_rest`. The E rows with the rays' own
flux factors then have E = J as their steady solution. `face_in` is off with it.

Files: `rays/sc_book.cpp` (Cartesian slab), `rays/sc_book_sph.cpp`, `.hpp` (spherical polar).

**Works on:** Cartesian slabs on one rank without layers; spherical-polar wedges with periodic walls, uniform
theta, one MeshBlock along x1, any blocks and ranks across. **Stops on:** several MeshBlocks along x1 and
2:1 layers (bsg), poles, mirror and vacuum theta walls, stretched theta, 2-D axisymmetry. The cubed sphere
is not covered.

## 1. The way of the light

Between the centres of two shells a ray shifts by (s2, s3) cells. The donor's light goes h = round(s/2) whole
cells through its own shell (its stem) to the face between the shells. The reader takes its share there by
the overlap table. It then goes h whole cells through the reader's shell to the centre. The rest of the
shift, about one cell, crosses the sides of cells on the face without gas, half of it along either axis first.

| form | cells walked per ray and shell, four stars |
|---|---|
| full (every part on its own) | 110-146 |
| merged (the first version) | 26-30 |
| this one | 7-9 |

## 2. Spherical polar

- **Amounts.** A ray's light times its facet's area (the table's). What the table gives a reader is booked as
  leaving the donor's side and as entering the reader's: one number, equal sums to round-off.
- **Volumes.** The lengths times areas of the stems in a cell add up to g V, g within about 20 % of 1. The rays
  take chi/g, and J is the booked light over g V. Then in - out = chi V (S - J) holds exactly. g is made
  once per table and kind of shell (the radii over the centre's alike), with unit light.
- **The rest of the way** lies in the upper of the two shells in both passes, so a ray and its reverse cross the
  same faces. Inward light crosses down at the reader's stem; outward light crosses up at the donor's stem's
  end. All shares of a reader end in the same cell, so their ways are summed along each row and column before
  they are booked.
- **Source.** S is linear in r inside a cell, from the face value (`ScCellFaceS`, as `ray_slope`) to the centre.
  The cell's J is S plus the mean of I - S, so the E row keeps its own emission.
- **First shell of a pass.** The general kernel gives the light at the centre; the books take the light at the
  face from it. Rays that turn in the first outward shell are not conservative there. That is harmless
  where the ray cut lies in thick gas, and wrong by tens of per cent in the first shell around a hollow core.
- **Time.** One implicit step at the centre (ScTdK), as today. E = J holds for steady light.
- **Integers.** The books are 64-bit integers in a unit made once per sweep. The result does not depend on
  threads, blocks or ranks (test `geo_book_sp`: bitwise).

## 3. Walls that turn the directions

The wall's map (`vet_gd_wall_flux`) keeps the light at the wall, not that of each cell by the areas of its
readers. The balance of the wall rows was off by 1 % on a 16-cell wedge, and E by up to 30 % there. So
(`ScBkWall`) the outward light that a cell sends through such a wall takes the factor with which all that its
rays gave is taken. A donor's ray that crosses such a wall does not walk: its half chord stays in its own cell,
so that given and taken light meet in the same cell. The readers' stems walk.

## 4. What the moment side takes

- J and the six one-sided face fluxes over J from the books, in `face_in`'s slots. No new restart state.
- D, K+-, H and C1 from the light at the centres, over its own J.
- The face sums of the momentum rows (`RayFaceSums`) as before.
- `ray_book_rest`: half ranges above 1 are held to 1 and the rest is a known flux.
- `ray_book_face_stress` (default off, NOT for use): the face momentum flux from the books instead of `RayFaceSums`; accuracy fails uniform_F (geo_exact_sp 0.059 against 0.0089) until face coverage is exact (afb9's exact-crossing walk). Only with books in every shell (no live `ray_book_hybrid` switch).

## 4b. Foot, exact crossings, wall factor (12-18, sp, CPU gates on obs, books on)

All keys are read only when named and off by default.

- `ray_book_foot`: a reader walks its own line from the upwind centre sphere. Its rank bug is fixed: a turned reader's donor whose own stem does not turn now gives the centre light on every rank (geo_book_sp ranks 0). Its turned-share bug is fixed too: a reader with turned shares walks the whole ray's light. Uniform end shells J-1 -0.0047/+0.0058 -> +0.0010/+0.0015; star_face_light dF_on 0.011 -> 0.0077 (H200).
- `ray_book_exact`: the line's own crossings of the theta cones and phi half planes. Coverage is unchanged to 0.1 %, because the linear staircase was already exact.
- Face coverage in a uniform field, one-sided booked/exact - 1, x2 / x3:

| variant | x2 | x3 |
|---|---|---|
| foot | +26 % | +31 % |
| + `ray_book_net` | +8 % | +12 % |
| + `ray_book_foot_source` | -1 % | -16 % |

  - The excess comes from the shares' way from the donor cell to the foot. The lines' own deficit (round(|s|) crossings) is -4 / -20 %.
  - `ray_book_net`: each side crossed both ways by a share and its line books the net once.
  - `ray_book_foot_source`: shares are taken at the foot as BKS_S. Not for use on sp: the feet of a direction land unevenly, so uniform_E 0.0117 -> 0.0415.
- `ray_book_wall_scale=false`: no ScBkWall factor; the wall map's excess or loss stays the cells' source BKS_S.
  - Each direction's light at the theta-seam rows: off by 24 % (foot) / 38 % (no foot) with the factor, 0.7 / 0.8 % without.
  - geo_wall_sp passes (0.955, both).
  - uniform_J 0.0083 -> 0.0042.
  - With foot: E_vac 0.054 -> 0.043 (passes).
  - geo_clump_sp passes.
- `ray_book_wall=1` (Sinkhorn shares) is broken: uniform_E 0.115, and 309 with foot.
- Still failing:
  - geo_exact_sp uniform_E about 0.011. E-J drifts with steps (max |I_d - 1| 0.006 after 1 step, 0.011 after 40).
  - geo_shadow_spw lateral 1.4-1.7, the rays' per-shell re-interpolation.

## 5. Next: several MeshBlocks along x1 and 2:1 layers (bsg) - design, not built

**Blocks along x1.** A level's first shell reads its donors from the x1 ghost shell, which `ScX1Hand` /
`ScOvHand` fill from the block above (inward) or below (outward), on this rank or another.
- **Donors' light at the stem's end.** The ghost donors are treated like the band's `sent` donors: their stem is
  walked again from the ghost's light with the ghost shell's gas (vgd_cs holds the x1 ghost shells) and its
  radii. That gives the same bits as the owner's own walk.
- **Books of the ghost shell.** The donors' own stems are booked by their owner (`ScBkGive` in its level's
  sweep). The reader side books into the ghost shell: inward light crosses down at the reader's start (the x1
  book), and the rest of the way lies in the upper shell, which is the ghost. So these books go to a ghost
  plane, and one x1 fold per level boundary and pass sends them to the owner block. Each fold is one message
  of 9 integers per lateral cell; the walls' ledger travels with it.
- **Order.** A level's last shell may not be closed (`ScBkClose`) before the next level's first shell has read it
  and the fold has arrived. Closing it one step later is enough, because the passes run level by level.
- **Volume factors** need nothing new: the kinds of shell come from the global radii.

**2:1 layers.** Here the overlap table's interface donors (`T.nl`, children z of `ScOvNb`) apply.
- **Where the rest of the way runs.** As now, in the upper shell's grid. A fine cell's index there is the
  coarse one's times two (or over two), so donor end E and reader start B are mapped into that grid. Example,
  inward from the coarse middle layer to a fine one below: the rest runs in coarse cells from E to B/2, and the
  x1 book is the coarse cell's low face. Outward from fine to coarse: the x1 book is at the fine donor's stem
  end (`ScBkGive`), and the rest runs in the coarse upper shell from E/2 to B.
- **The solver's 2:1 interface faces (`cln_lay`).** I have to check which one-sided slot they read:
  - the coarse cell's own slot, holding the sum over its four fine faces;
  - or the four fine cells' slots.
  A one-sided book is always made in the cell the light leaves, so both sides are available.
- **Turned rays in the fine shell below a coarse one** come from the table as now.

**Poles:** not planned (no star has them).

**Tests:**
- geo_book on an x1-split sp mesh: bitwise against one block, 1 and 4 ranks, a restart.
- clump and graze on a layered wedge.
- bsg's deck: steady start and a few steps, E/J and its warnings.

## 6. ray_book_local: the books in ray_local's frame (hand-off 12-19)

Branch ray-book-local (worktree /resnick/scratch/jingze/wt_rb_local), local commits only.

**Keys** (read only when named): `ray_book_local` (with ray_local, ray_book); `ray_book_local_table`
(default on with it); `ray_book_local_split` (feet + walk kernels, needs the table); `ray_book_local_way`
(true); `ray_book_vd` (2: coverage by label); `ray_book_srcw` (the books' source times the faces' w: use
it); `ray_book_local_jown` (J from the reader's own shell); `ray_book_local_lb`, `_lbw`, `_lbc` (launch bounds);
`ray_book_local_cshare`, `_vfcache`, `_fuse` (a4187's; fuse is refused with split); `ray_book_local_kf`
(a1e294's numbering); `ray_book_local_diag` (BKS_S / given per shell, BKLBAL cell balance).

**Default candidate set (USER 12-19):** with `ray_local` and `ray_book_local` named true,
`ray_book_local_jown`, `ray_book_face_f`, `ray_local_cons` (`ray_local_cons_t3` 2), `ray_book_local_tlab`
and `ray_local_ring` are true unless named (RadiationVet::BookLocalDefaults, rad_vet_params.cpp). Each
default is added to the deck, so the parameter dump and a restart file name it; a run with none of them
named is bitwise the run with all five named true. Where a default is illegal it stays false: cons
without `ray_local_mu=3`, tlab with `ray_book_local_table=false`, ring with cons and t3 1. One startup
line (the recipe log) gives the effective values. Name any of them false to turn it off. Runs without
ray_book_local read none of these keys and are unchanged. A restart file written before this default
that did not name them takes the new defaults.

**Files and owners:** rays/sc_book_loc.hpp (walkers ScBkLWalk, ScBkLWalkT, labels ScBkLDirs) and
rays/sc_book_loc.inc (Begin with the unit passes for vf and the coverage by label, Load, Read =
ScBkLocR feet / ScBkLocW walk, Give, Close): the books-local owner. rays/sc_book_loc_drv.inc (the
passes) and launch keys: a4187. ScLocSolve::Corners and the rest of sc_loc_sweep.cpp: ray_local's
owner (a4187 for ringwin). sc_book_sph.cpp (folds, close, gas): shared with the Cartesian books (a26b).

**How a ray is booked:** the feet take the corners' light (ScLocSolve::Corners, or cshare's pre-pass),
book each share as BKS_S at its corner and its way to the foot's cell; the walk follows the line from
the foot to the reader's centre with exact crossings (cones, half planes, the face spheres; the centre
sphere a split), books J by each piece's label (the set direction nearest the piece's own in its cell's
frame) and each side crossed out of the cell left; givers book - their light as BKS_S; the pass's last
shells walk their light out of the mesh.  Weights w |mu| sin(theta); volume factors and per-label
coverage from unit-light passes, phi-free (a phi-free volume for the labels' coverage: layout bits).

**Build and gate:** tarball the worktree (exclude .git, kokkos), CUDA via
`CC=1 NJ=32 bash bldtree/fastbld_cc2.sh TGZ rbls_<PROBLEM> <PROBLEM>` in a Caltech CPU sbatch (fixed OUT
names: incremental); GPU gates one line in dbg_1216/gateq/<ARM>.req "TESTS EXE STAR KEYS"; CPU bitwise
on obs /scratch/jma/rbl_1218 (ob_build.sbatch, ob_test.sbatch N TEST ARMS, bcmp.py), epl when obs is
full (`sinfo -a`).  Suite test star_book_prod: the star deck as m35mms runs it (Doppler, a ray cut,
blocks smaller than the band), ranks and restart bitwise.

**State (12-19, evening, ray-book-local e7318bb4b+):** the candidate set (scheme + jown + face_f +
ray_local_cons + tlab + ray_local_ring) on GPU (RBLc, 5c74ee070) and CPU: geo_exact_sp whole (uniform 0,
E_vac 0.024, F_vac 0.0034), star_face_light 0.0097, star_book_prod, geo_book_sp, geo_clump_sp, geo_x1_sp
(1 block vs 2, 4 along x1, 4 ranks, 2x2 on 4 ranks, restart) pass; restart_sp, dt_retry bitwise; geo_wall_sp
(ratio 0.949, L1 0.105) and geo_shadow_spw (L1_lateral) fail (ray_local's foot).  jown, face_f, cons,
tlab, ring default on with ray_book_local since 12-19 (USER).

**Fixed 12-19:** restart / dt_retry (vgd_hin's books' bath sums in the record, key ray_book_hin_rst, and
the retry copies); uniform field (the inner face's cone ring mirrored in the walk-out; unit passes at
2^49); several MeshBlocks along x1 (levels, ghost plane rows 2 np.., ScBkX1Fold / ScBkX1Vf, the owner's
last shell closed one step later, even meshblock/nx1; ScBkLists by x1 row; Begin's t5 halos with vgd_hlv
-1); 2:1 layers (ab85's fold, BkLAreaF f^2 units).

**Open:** wall/shadow (ray_local's foot); layered blocks_lat 3.4e-11 (the layered gas's round-off);
order_space_mid interior (books + cons 2.42/2.49/2.16 on 9433d6b52; cons lowers plain ray_local).


**2:1 layers (ray_book_local, 12-19; rays/sc_book_loc_x1.cpp).** A reader's x1 ghost shell across an
interface is in the reader's own lateral grid: its gas from LayerBV, its light from ScX1Layer. So the walk is
the one used without layers, and the 4 <-> 1 mapping is all in the fold:
- `ScBkX1FoldLay` first folds the ghost plane laterally inside its own level (ScBkFold of slot 2; its halo
  rows are then zeroed). Its interior rows then cross through LayerBV's kCC plan, each int64 as two exact
  Reals of 32 bits.
- A coarser receiver adds the sum of each cell's 2 x 2 children. Its x2 low/high face takes only the
  children with even/odd j, and x3 the same by k; a face between two children belongs to neither side.
- A finer receiver takes an exact integer share of its coarse cell: quarters for J, x1 faces and the other
  volume slots; halves for a face, given only to the children on it. Unit passes treat every slot as a
  volume slot.
- Every book is moved and none is made, so the sums over the mesh are exact on any layout.
- The units: every level books with add.sc x LayF(lv)^2 (`BkLAreaF`), i.e. in the finest layer's ray area.
  ScBkClose's global dx2 dx3 then holds on every layer, and vf stays ~1.
- `ScBkX1VfLay`: a fine ghost takes its coarse cell's factors and a coarse one the mean of its children
  (vgd_bkvdf by rows, phi-free). The halo of those ghost shells comes from ScHaloCs.
- ScBkLists takes each row's own lateral grid (N2/f, N3/f).
- The layered flag is `pm->layered`, not the rank-local `vgd_x1lay`: the lateral fold and the exchange
  involve every rank.
- Gate: geo_layer_sp with the books (1 vs 4 ranks and a restart bitwise, MeshBlocks of half the lateral
  cells at round-off).
