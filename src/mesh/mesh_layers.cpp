//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file mesh_layers.cpp
//! \brief layered lateral refinement (see mesh_layers.hpp): the layers' keys, their
//! MeshBlock list and neighbours, and the exchanges across the interfaces.
//!
//!  called from: mesh/build_tree.cpp, mesh/meshblock.cpp, hydro/hydro_tasks.cpp,
//!               mhd/mhd_tasks.cpp
//!  calls into: bvals/ (SeamCorners)

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "athena.hpp"
#include "globals.hpp"
#include "parameter_input.hpp"
#include "mesh.hpp"
#include "meshblock.hpp"
#include "meshblock_pack.hpp"
#include "nghbr_index.hpp"
#include "mesh_layers.hpp"
#include "meshblock_tree.hpp"
#include "prolongation.hpp"
#include "coordinates/coordinates.hpp"
#include "bvals/bvals.hpp"
#include "coordinates/cubed_sphere.hpp"
#include "hydro/hydro.hpp"
#include "hydro/hydro_mergelat.hpp"
#include "mhd/mhd.hpp"
#include "diffusion/conduction.hpp"
#include "rad_vet/closure/rays/sc_halo.hpp"   // (IPC helpers: VETG, ScIpcSetN / WaitN)
using radvet::ScIpcSetN;
using radvet::ScIpcWaitN;
using radvet::VGD_IPC_NS;
#include "rad_vet/rad_vet.hpp"
#include "utils/eint_from_cons.hpp"

namespace {
void LayFatal(const std::string &why) {
  std::cout << "### FATAL ERROR in " << __FILE__ << std::endl << "<mesh>/layer_f: " << why
            << std::endl;
  std::exit(EXIT_FAILURE);
}
std::vector<std::string> LaySplit(std::string s) {
  for (auto &c : s) {if (c == ':') c = ',';}   // (sbatch --export splits on commas)
  std::vector<std::string> out;
  std::stringstream ss(s);
  std::string tok;
  while (std::getline(ss, tok, ',')) {if (!tok.empty()) out.push_back(tok);}
  return out;
}
// floor division by 2, a cell's or face's index on the coarser layer
KOKKOS_INLINE_FUNCTION int Fd2(const int a) {return (a >= 0) ? a/2 : -((1 - a)/2);}
// q over an area or length a; 0 on a pole's zero-area face or zero-length edge
KOKKOS_INLINE_FUNCTION Real LayDiv(const Real q, const Real a) {
  return (a != 0.0) ? q/a : 0.0;
}
KOKKOS_INLINE_FUNCTION Real MinMod(const Real a, const Real b) {
  return (a*b <= 0.0) ? 0.0 : ((fabs(a) < fabs(b)) ? a : b);
}
// spherical polar: the x1 face's mean arm over r, int sin^2 / int sin over [thl, thr]
// (HydroAmTorque's rb1)
KOKKOS_INLINE_FUNCTION Real LayRbar(const Real thl, const Real thr) {
  const Real dc = cos(thl) - cos(thr);
  return (dc > 0.0) ? (0.5*(thr - thl) - 0.25*(sin(2.0*thr) - sin(2.0*thl)))/dc : 0.0;
}
// the cell-centre rhat and tangential unit vectors (sp e_theta, e_phi at (a, b) = (theta,
// phi); cs e_xi, e_eta at mesh coordinates (a, b) on panel p) and their cosine cc
KOKKOS_INLINE_FUNCTION void LayBasis(const bool cs, const int p, const Real a,
                                     const Real b, Real *rh, Real *b1, Real *b2,
                                     Real &cc) {
  if (!cs) {hydro::MlatBasisSp(a, b, rh, b1, b2); cc = 0.0; return;}
  cubed_sphere::PanelToCart(p, 0.25*M_PI*a, 0.25*M_PI*b, rh);
  cubed_sphere::PanelTangents(p, 0.25*M_PI*a, 0.25*M_PI*b, b1, b2);
  const Real n = 1.0/sqrt(rh[0]*rh[0] + rh[1]*rh[1] + rh[2]*rh[2]);
  for (int q = 0; q < 3; ++q) rh[q] *= n;
  cc = b1[0]*b2[0] + b1[1]*b2[1] + b1[2]*b2[2];
}
// cubed sphere: the gnomonic solid angle's corner potential at mesh coordinates (x, y)
// (coordinates.cpp's GnomonicCornerOmega)
KOKKOS_INLINE_FUNCTION Real LayOmega(const Real x, const Real y) {
  const Real X = tan(0.25*M_PI*x), Y = tan(0.25*M_PI*y);
  return atan(X*Y/sqrt(1.0 + X*X + Y*Y));
}
// cubed sphere: the block one step (o2, o3) from l on a row of nb x nb blocks per panel,
// across the seams as MeshBlockTree::FindNeighborGlobal: x2 first, then x3 in the panel
// reached
LogicalLocation CsStep(const Mesh *pm, MeshBlockTree *t, LogicalLocation l, const int o2,
                       const int o3, const int nb) {
  const int f = (l.lx2 + o2 < 0 || l.lx2 + o2 >= nb) ? (o2 > 0) :
                ((l.lx3 + o3 < 0 || l.lx3 + o3 >= nb) ? 2 + (o3 > 0) : -1);
  if (f < 0) return {l.lx1, l.lx2 + o2, l.lx3 + o3, l.level, l.panel};
  if (f >= 2) l.lx2 += o2;
  const PanelNeighbors pn = pm->panel_neighbors[l.panel][f];
  l = t->TransformToPanel(l, pn.nb_panel, pn.nb_face, pn.rev_ax, pn.swap_ax, nb);
  if (f >= 2 || o3 == 0) return l;
  const int s = (pn.rev_ax == 1) ? -o3 : o3;
  return CsStep(pm, t, l, pn.swap_ax ? s : 0, pn.swap_ax ? 0 : s, nb);
}
// the info slots of LayerBV::inf: role (0 none, 1 this side is finer, 2 coarser), the
// lateral type (0 same, 1 the other layer is coarser, 2 finer), first global
// lateral cell, the layer's cells, the staging bases (ghost kinds; face-sum kinds)
enum {iTyp, iT2, iG2, iG3, iN2, iN3, iB2, iB3, iC2, iC3, iNInf};
static_assert(iG2 == LayerBV::kInfG2 && iG3 == LayerBV::kInfG3 && iB2 == LayerBV::kInfB2 &&
              iB3 == LayerBV::kInfB3, "LayerBV's public inf column ids");
int TypeOf(const int fo, const int f) {return (fo == f) ? 0 : ((fo > f) ? 1 : 2);}
// row r's interface on side s (0: below, 1: above), or role 0
void SideTypes(const Mesh *pm, const int r, const int s, int &role, int &t2) {
  role = t2 = 0;
  const int ro = r + 2*s - 1;
  if (ro < 0 || ro >= pm->lay_nrow) return;
  t2 = TypeOf(pm->lay_f[ro], pm->lay_f[r]);
  // (x1, layer_f1 / layer_rows: an x1 neighbour of the same lateral grid is a plain
  // neighbour, its x1 geometry the true one (X1Glob))
  role = (t2 == 1) ? 1 : ((t2 == 2) ? 2 : 0);
}
// the other layer's index range [a, e] of a receiver's lateral range g0 .. g0 + n - 1
// (ghosts included unless csum: the face sums), and the staging base a
void LatRange(const int t, const int g0, const int n, const int ng, const bool face,
              const bool csum, int &a, int &e) {
  const int fc = face ? 1 : 0;
  if (csum) {
    a = (t == 2) ? 2*g0 : g0;
    e = (t == 2) ? 2*(g0 + n) - 1 + fc : g0 + n - 1 + fc;
  } else if (t == 1) {
    a = Fd2(g0 - ng) - 1; e = Fd2(g0 + n + ng - 1 + fc) + 1;
  } else if (t == 2) {
    a = 2*(g0 - ng); e = 2*(g0 + n + ng) - 1 + fc;
  } else {
    a = g0 - ng - 1; e = g0 + n + ng + fc;
  }
}
}  // namespace

//----------------------------------------------------------------------------------------
//! \fn void Mesh::LayerSetup
//! \brief reads <mesh>/layer_f, layer_x1 (read only when layer_f is named) and sets the
//! lateral factor of each x1 root row

void Mesh::LayerSetup(ParameterInput *pin) {
  layered = pin->DoesParameterExist("mesh", "layer_f");
  if (!layered) return;
  if (multilevel || one_d) {
    LayFatal("needs a 2-D or 3-D mesh without <mesh_refinement>");
  }
  std::vector<int> f;
  for (auto &t : LaySplit(pin->GetString("mesh", "layer_f"))) f.push_back(std::stoi(t));
  std::vector<Real> x;
  if (pin->DoesParameterExist("mesh", "layer_x1")) {
    for (auto &t : LaySplit(pin->GetString("mesh", "layer_x1"))) {
      x.push_back(std::stod(t));
    }
  }
  if (f.empty() || x.size() + 1 != f.size()) {
    LayFatal("layer_x1 must name one interface fewer than layer_f has layers");
  }
  for (std::size_t l = 0; l < f.size(); ++l) {
    if (f[l] < 1 || (f[l] & (f[l] - 1)) != 0 || nmb_rootx2 % f[l] != 0 ||
        (three_d && nmb_rootx3 % f[l] != 0)) {
      LayFatal("each factor must be a power of 2 that divides the MeshBlocks along x2 "
               "(and x3)");
    }
    if (l > 0 && f[l] != f[l-1] && f[l] != 2*f[l-1] && f[l-1] != 2*f[l]) {
      LayFatal("neighbouring layers must differ by at most a factor 2 (2:1)");
    }
    if (use_polar_boundary && (nmb_rootx3/f[l]) % 2 != 0) {
      LayFatal("polar x2 boundaries need an even number of MeshBlocks along x3 in each "
               "layer (the block across the pole)");
    }
  }
  // (the whole-mesh counts and spacing read elsewhere are then the finest rows')
  if (*std::min_element(f.begin(), f.end()) != 1) {
    LayFatal("the finest layer's factor must be 1 (the mesh's nx2, nx3 are its cells)");
  }
  if (use_cubed_sphere) {
    CsPanelCheck(mesh_indcs.nx2/(*std::max_element(f.begin(), f.end())), "mesh/layer_f");
  }
  // <mesh>/layer_rows = k_0, k_1, ...: layer l is k_l MeshBlock rows of the same x1 cells
  // (meshblock nx1) over its extent, the interfaces anywhere; x1 is then refined by the
  // rows' spacing (any ratio), the x1 neighbours of equal lateral factor are plain ones
  lay_rows = pin->DoesParameterExist("mesh", "layer_rows");
  if (lay_rows) {
    if (pin->DoesParameterExist("mesh", "layer_f1")) {
      LayFatal("layer_rows and layer_f1 exclude each other");
    }
    std::vector<int> k;
    for (auto &t : LaySplit(pin->GetString("mesh", "layer_rows"))) {
      k.push_back(std::stoi(t));
    }
    int nk = 0;
    for (int v : k) nk += v;
    if (k.size() != f.size() || *std::min_element(k.begin(), k.end()) < 1 ||
        nk != nmb_rootx1) {
      LayFatal("layer_rows must name one row count >= 1 per layer, summing to <mesh>/nx1 "
               "/ <meshblock>/nx1");
    }
    std::vector<Real> e(1, mesh_size.x1min);
    for (Real v : x) {
      if (!(v > e.back() && v < mesh_size.x1max)) {
        LayFatal("layer_x1 must increase inside (x1min, x1max)");
      }
      e.push_back(v);
    }
    e.push_back(mesh_size.x1max);
    lay_f.clear(); lay_f1.clear(); lay_x1e.clear();
    for (std::size_t l = 0; l < f.size(); ++l) {
      for (int r = 0; r < k[l]; ++r) {
        lay_f.push_back(f[l]);
        lay_f1.push_back(1);
        lay_x1e.push_back(LeftEdgeX(r, k[l], e[l], e[l+1]));
      }
    }
    lay_x1e.push_back(mesh_size.x1max);
  }
  std::vector<int> f1(f.size(), 1);
  if (pin->DoesParameterExist("mesh", "layer_f1")) {
    f1.clear();
    for (auto &t : LaySplit(pin->GetString("mesh", "layer_f1"))) {
      f1.push_back(std::stoi(t));
    }
  }
  if (f1.size() != f.size()) LayFatal("layer_f1 must name one factor per layer");
  if (*std::min_element(f1.begin(), f1.end()) != 1) {
    LayFatal("layer_f1: the finest layer's factor must be 1 (the mesh's nx1)");
  }
  for (std::size_t l = 0; l < f.size(); ++l) {
    if (f1[l] < 1 || (f1[l] & (f1[l] - 1)) != 0) LayFatal("layer_f1: powers of 2");
    if (l > 0 && f1[l] != f1[l-1] && f1[l] != 2*f1[l-1] && f1[l-1] != 2*f1[l]) {
      LayFatal("neighbouring layers' x1 factors must differ by at most 2 (2:1)");
    }
    if (l > 0 && f[l] == f[l-1] && f1[l] == f1[l-1] && !lay_rows) {
      LayFatal("neighbouring layers with the same factors are one layer");
    }
  }
  // the layer of each root row (the mesh's nx1 / meshblock nx1 rows), then the
  // MeshBlock rows: a layer with x1 factor q joins q root rows into one
  std::vector<int> lid(nmb_rootx1, 0);
  const Real tol = 1.0e-10*(mesh_size.x1max - mesh_size.x1min);
  for (std::size_t l = 0; l < x.size() && !lay_rows; ++l) {
    int r0 = -1;
    for (int r = 1; r < nmb_rootx1; ++r) {
      if (std::fabs(LeftEdgeX(r, nmb_rootx1, mesh_size.x1min, mesh_size.x1max) - x[l])
          <= tol) r0 = r;
    }
    if (r0 < 0 || (l > 0 && x[l] <= x[l-1])) {
      LayFatal("each layer_x1 must be an inner MeshBlock x1 edge, increasing");
    }
    for (int r = r0; r < nmb_rootx1; ++r) lid[r] = static_cast<int>(l) + 1;
  }
  if (!lay_rows) lay_f.clear(), lay_f1.clear(), lay_x1e.clear();
  for (int r = 0; r < nmb_rootx1 && !lay_rows;) {
    const int l = lid[r], q = f1[l];
    if (r + q > nmb_rootx1 || lid[r + q - 1] != l) {
      LayFatal("a layer with x1 factor q needs a multiple of q mesh MeshBlock rows");
    }
    lay_f.push_back(f[l]);
    lay_f1.push_back(q);
    lay_x1e.push_back(LeftEdgeX(r, nmb_rootx1, mesh_size.x1min, mesh_size.x1max));
    r += q;
  }
  if (!lay_rows) lay_x1e.push_back(mesh_size.x1max);
  lay_nrow = static_cast<int>(lay_f.size());
  const std::string ord = pin->GetOrAddString("mesh", "layer_order", "row");
  if (ord != "row" && ord != "column") LayFatal("layer_order must be row or column");
  lay_col = (ord == "column");
  // (Cartesian x1 layers: the x1 arrays of a stretched x1, CoordCartesianStretch)
  if (LayX1() && !use_spherical_polar && !use_cubed_sphere) cart_str1 = true;
  if (mesh_bcs[BoundaryFace::inner_x1] == BoundaryFlag::periodic &&
      (lay_f.front() != lay_f.back() || lay_f1.front() != lay_f1.back())) {
    LayFatal("a periodic x1 needs the same factors in the first and the last layer");
  }
  if (global_variable::my_rank == 0) {
    std::cout << "<mesh>: " << f.size() << " x1 layers, lateral factors";
    for (int v : f) std::cout << " " << v;
    std::cout << ", x1 factors";
    for (int v : f1) std::cout << " " << v;
    std::cout << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void LayerCheck
//! \brief stage A (hydro / MHD), D (spherical polar: hydro, MHD, <rad_vet>), CS4 (cubed
//! sphere: <rad_vet>, with <mhd> too):
//! every other module and the hydro options whose exchanges assume one level stop the
//! run; then the geometry (LayerBV::Geometry, after the coordinates)

void LayerCheck(MeshBlockPack *pp) {
  std::string no;
  // (stages B, C: <rad_vet> on lateral layers)
  if (pp->prad != nullptr) no = "<radiation>";
  if (pp->ppart != nullptr || pp->pgrav != nullptr || pp->padm != nullptr ||
      pp->pnr != nullptr || pp->pdyngr != nullptr) {
    no = "particles, self-gravity or relativity";
  }
  if (pp->phydro != nullptr && pp->phydro->pmlat != nullptr) no = "<hydro>/merge_lat";
  if (pp->phydro != nullptr && pp->pmhd != nullptr) no = "<hydro> with <mhd>";
  if ((pp->phydro != nullptr && (pp->phydro->psbox_u || pp->phydro->porb_u)) ||
      (pp->pmhd != nullptr && (pp->pmhd->psbox_u || pp->pmhd->porb_u))) {
    no = "the shearing box (its x2 shifts walk the whole mesh's MeshBlock tree)";
  }
  // (stage D: spherical polar with <hydro> or <mhd> and <rad_vet>: its x1 faces carry E
  // and the radial momentum, their areas the hydro's; L_z rides the x3 faces; CS4: the
  // cubed sphere's the same)
  // (the implicit / super-time-stepped transverse conduction exchanges its own ghosts)
  if ((pp->phydro != nullptr && pp->phydro->pcond != nullptr &&
       pp->phydro->pcond->pbval_tr != nullptr) ||
      (pp->pmhd != nullptr && pp->pmhd->pcond != nullptr &&
       pp->pmhd->pcond->pbval_tr != nullptr)) {
    no = "<hydro>/<mhd> rad_implicit_ang or rad_sts_all (conduction_transverse.cpp)";
  }
  if (!no.empty()) LayFatal("not supported yet with " + no);
  pp->pmesh->play->Geometry();
}

//----------------------------------------------------------------------------------------
//! \fn std::vector<LogicalLocation> Mesh::LayerList
//! \brief the layered mesh's MeshBlocks, panel by panel (cubed sphere), then row by row
//! along x1, x2 fastest (empty if the mesh is not layered); all on the root level

std::vector<LogicalLocation> Mesh::LayerList() const {
  std::vector<LogicalLocation> ll;
  for (int p = 0; p < npanels && layered; ++p) {
    for (int r = 0; r < lay_nrow; ++r) {
      const int nb2 = nmb_rootx2/lay_f[r], nb3 = three_d ? nmb_rootx3/lay_f[r] : 1;
      for (int k = 0; k < nb3; ++k) {
        for (int j = 0; j < nb2; ++j) ll.push_back({r, j, k, root_level, p});
      }
    }
  }
  if (!lay_col) return ll;
  // <mesh>/layer_order = column: by (panel, super-column, fine column, row), so a rank's
  // contiguous gid range holds every row of its columns (a block's fine column is that of
  // its first child)
  const int fm = *std::max_element(lay_f.begin(), lay_f.end());
  auto key = [&](const LogicalLocation &l) {
    const int f = lay_f[l.lx1], jf = l.lx2*f, kf = l.lx3*f;
    return std::make_tuple(l.panel, kf/fm, jf/fm, kf, jf, static_cast<int>(l.lx1));
  };
  std::stable_sort(ll.begin(), ll.end(), [&](const LogicalLocation &a,
                                             const LogicalLocation &b) {
    return key(a) < key(b);
  });
  return ll;
}

//----------------------------------------------------------------------------------------
//! n void Mesh::LayerGids
//! rief lay_gid: the gid of each block by its row-order index (panel, row, k, j), from
//! lloc_eachmb (either layer_order)

void Mesh::LayerGids() {
  std::vector<int> off(lay_nrow + 1, 0);
  for (int r = 0; r < lay_nrow; ++r) {
    off[r+1] = off[r] + (nmb_rootx2/lay_f[r])*(three_d ? nmb_rootx3/lay_f[r] : 1);
  }
  lay_gid.assign(nmb_total, -1);
  for (int g = 0; g < nmb_total; ++g) {
    const LogicalLocation &l = lloc_eachmb[g];
    lay_gid[l.panel*off[lay_nrow] + off[l.lx1] + l.lx3*(nmb_rootx2/lay_f[l.lx1]) +
            l.lx2] = g;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void MeshBlock::SetNeighborsLayered
//! \brief the same-layer neighbours (as on a uniform mesh, cubed-sphere seams as the
//! tree's); a neighbour across an interface is left empty, LayerBV fills those ghosts

void MeshBlock::SetNeighborsLayered(int *ranklist) {
  Mesh *pm = pmy_pack->pmesh;
  nnghbr = pm->two_d ? 24 : 56;
  const int nmb = pmy_pack->nmb_thispack;
  Kokkos::realloc(nghbr, nmb, nnghbr);
  for (int m = 0; m < nmb; ++m) {
    for (int n = 0; n < nnghbr; ++n) nghbr.h_view(m,n) = {-1, -1, -1, -1, -1, -1};
  }
  const int nrow = pm->lay_nrow;
  std::vector<int> off(nrow + 1, 0);
  for (int r = 0; r < nrow; ++r) {
    off[r+1] = off[r] + (pm->nmb_rootx2/pm->lay_f[r])*
                        (pm->three_d ? pm->nmb_rootx3/pm->lay_f[r] : 1);
  }
  const bool p1 = pm->mesh_bcs[BoundaryFace::inner_x1] == BoundaryFlag::periodic;
  const bool p2 = pm->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic;
  const bool p3 = pm->mesh_bcs[BoundaryFace::inner_x3] == BoundaryFlag::periodic;
  const int o3 = pm->three_d ? 1 : 0;
  for (int m = 0; m < nmb; ++m) {
    const LogicalLocation &l = pm->lloc_eachmb[mb_gid.h_view(m)];
    for (int ox3 = -o3; ox3 <= o3; ++ox3) {
      for (int ox2 = -1; ox2 <= 1; ++ox2) {
        for (int ox1 = -1; ox1 <= 1; ++ox1) {
          if (ox1 == 0 && ox2 == 0 && ox3 == 0) continue;
          int r = l.lx1 + ox1;
          if (r < 0 || r >= nrow) {
            if (!p1) continue;
            r = (r + nrow) % nrow;
          }
          if (pm->lay_f[r] != pm->lay_f[l.lx1]) continue;   // an interface
          const int nb2 = pm->nmb_rootx2/pm->lay_f[r];
          const int nb3 = pm->three_d ? pm->nmb_rootx3/pm->lay_f[r] : 1;
          const LogicalLocation q = pm->use_cubed_sphere ?
              CsStep(pm, pm->panel_trees[0].get(), l, ox2, ox3, nb2) :
              LogicalLocation{r, l.lx2 + ox2, l.lx3 + ox3, l.level, l.panel};
          int j = q.lx2, k = q.lx3;
          // (across a pole: the block at phi + pi, as MeshBlockTree::FindNeighborGlobal)
          const bool pole = pm->use_polar_boundary && (j < 0 || j >= nb2);
          if (pole) {
            j = (j < 0) ? 0 : nb2 - 1;
            k = (k + nb3/2) % nb3;
          } else if (j < 0 || j >= nb2) {
            if (!p2) continue;
            j = (j + nb2) % nb2;
          }
          if (k < 0 || k >= nb3) {
            if (!p3) continue;
            k = (k + nb3) % nb3;
          }
          const int gid = pm->lay_gid[q.panel*off[nrow] + off[r] + k*nb2 + j];
          NeighborBlock &nb = nghbr.h_view(m, NeighborIndex(ox1, ox2, ox3, 0, 0));
          nb = {gid, l.level, ranklist[gid], pole ? NeighborIndex(-ox1, ox2, -ox3, 0, 0) :
                ((q.panel == l.panel) ? NeighborIndex(-ox1, -ox2, -ox3, 0, 0) :
                 pm->NeighborIndexPanel(-ox1, -ox2, -ox3, 0, 0, l.panel, q.panel)),
                q.panel, pole ? 1 : -1};
        }
      }
    }
  }
  nghbr.modify_host();
  nghbr.sync_device();
}

//----------------------------------------------------------------------------------------
//! \fn LayerBV::LayerBV
//! \brief the interfaces of this rank's MeshBlocks and the exchange plans

LayerBV::LayerBV(MeshBlockPack *pp) : pmy_pack(pp), inf("lay_inf", 1, 1),
                                      nfb("lay_nfb", 1), nob("lay_nob", 1, 1, 1, 1),
                                      nophi("lay_nophi", 1, 1, 1, 1) {
  Mesh *pm = pp->pmesh;
  auto &id = pm->mb_indcs;
  const int nmb = pp->nmb_thispack, ng = id.ng;
  n1s = 2*ng + 1;
  n2s = 2*(id.nx2 + 2*ng) + 2;
  n3s = pm->three_d ? 2*(id.nx3 + 2*ng) + 2 : 2;
  per2 = pm->mesh_bcs[BoundaryFace::inner_x2] == BoundaryFlag::periodic;
  per3 = pm->mesh_bcs[BoundaryFace::inner_x3] == BoundaryFlag::periodic;
  pol2 = pm->use_polar_boundary;
  Kokkos::realloc(inf, 2*nmb, static_cast<int>(iNInf));
  for (int m = 0; m < nmb; ++m) {
    const LogicalLocation &l = pm->lloc_eachmb[pp->gids + m];
    for (int s = 0; s < 2; ++s) {
      int *q = &inf.h_view(2*m + s, 0);
      for (int n = 0; n < iNInf; ++n) q[n] = 0;
      SideTypes(pm, l.lx1, s, q[iTyp], q[iT2]);
      if (q[iTyp] == 0) continue;
      const int f = pm->lay_f[l.lx1];
      int e;
      q[iG2] = l.lx2*id.nx2;
      q[iG3] = pm->three_d ? l.lx3*id.nx3 : 0;
      q[iN2] = pm->mesh_indcs.nx2/f;
      q[iN3] = pm->three_d ? pm->mesh_indcs.nx3/f : 1;
      LatRange(q[iT2], q[iG2], id.nx2, ng, false, false, q[iB2], e);
      LatRange(q[iT2], q[iG2], id.nx2, ng, false, true, q[iC2], e);
      if (pm->three_d) {
        LatRange(q[iT2], q[iG3], id.nx3, ng, false, false, q[iB3], e);
        LatRange(q[iT2], q[iG3], id.nx3, ng, false, true, q[iC3], e);
      }
    }
  }
  inf.modify_host();
  inf.sync_device();
#if MPI_PARALLEL_ENABLED
  MPI_Comm_dup(MPI_COMM_WORLD, &comm);
#endif
  for (int k = 0; k < kNKind; ++k) BuildPlan(static_cast<Kind>(k));
  // (IpcInit off: its device spin can wait circularly on the ray halo's IPC with many
  // x1 levels; the MPI path until that is ordered)
}

//----------------------------------------------------------------------------------------
//! \fn void LayerBV::IpcInit
//! \brief same-node IPC for a plan (CUDA, HIP): every remote peer on this node, else the
//! MPI path; handles, my slot and my records' offset in each peer's receive buffer
//! swapped once. Collective (every rank)

void LayerBV::IpcInit(Kind kind, int nvx) {
  Plan &p = plan[kind];
  p.ipc = -1;
#if MPI_PARALLEL_ENABLED && (defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP))
  const int me = global_variable::my_rank;
  std::vector<int> iq, roff(p.peer.size()), soff(p.peer.size());
  for (std::size_t q = 0, a = 0, c = 0; q < p.peer.size(); ++q) {
    if (p.peer[q] != me) iq.push_back(static_cast<int>(q));
    soff[q] = static_cast<int>(a);
    roff[q] = static_cast<int>(c);
    a += p.scnt[q];
    c += p.rcnt[q];
  }
  const int np = static_cast<int>(iq.size());
  MPI_Comm node;
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, me, MPI_INFO_NULL, &node);
  int nn, ok = (np <= VGD_IPC_NS) ? 1 : 0;
  MPI_Comm_size(node, &nn);
  std::vector<int> nodeg(nn);
  MPI_Allgather(&me, 1, MPI_INT, nodeg.data(), 1, MPI_INT, node);
  MPI_Comm_free(&node);
  for (int q : iq) {
    if (std::find(nodeg.begin(), nodeg.end(), p.peer[q]) == nodeg.end()) ok = 0;
  }
  p.nvx = nvx;
  p.hx = static_cast<std::size_t>(std::max(p.nr, 1))*nvx;
  if (ok && np > 0) {
    if (VETG(Malloc)(reinterpret_cast<void **>(&p.ib), 2*p.hx*sizeof(Real)) !=
        VETG(Success)) ok = 0;
#if defined(KOKKOS_ENABLE_HIP)
    if (ok && hipExtMallocWithFlags(reinterpret_cast<void **>(&p.isg),
                                    VGD_IPC_NS*sizeof(long long),  // NOLINT(runtime/int)
                                    hipDeviceMallocUncached) != hipSuccess) ok = 0;
#else
    if (ok && cudaMalloc(reinterpret_cast<void **>(&p.isg),
                         // NOLINTNEXTLINE(runtime/int)
                         VGD_IPC_NS*sizeof(long long)) != cudaSuccess) ok = 0;
#endif
    if (ok && VETG(Malloc)(reinterpret_cast<void **>(&p.ier), sizeof(int)) !=
        VETG(Success)) ok = 0;
    if (ok) {
      (void)VETG(Memset)(p.isg, 0, VGD_IPC_NS*sizeof(long long));  // NOLINT(runtime/int)
      (void)VETG(Memset)(p.ier, 0, sizeof(int));
      (void)VETG(DeviceSynchronize)();
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, comm);
  if (ok && np > 0) {
    VETG(IpcMemHandle_t) hb, hs;
    (void)VETG(IpcGetMemHandle)(&hb, p.ib);
    (void)VETG(IpcGetMemHandle)(&hs, p.isg);
    struct Info {VETG(IpcMemHandle_t) b, s; std::size_t hx; int off, slot;};
    std::vector<Info> mine(np), theirs(np);
    std::vector<MPI_Request> rq(2*np);
    for (int k = 0; k < np; ++k) {
      mine[k] = Info{hb, hs, p.hx, roff[iq[k]], k};
      MPI_Irecv(&theirs[k], sizeof(Info), MPI_BYTE, p.peer[iq[k]], 9200 + kind, comm,
                &rq[k]);
    }
    for (int k = 0; k < np; ++k) {
      MPI_Isend(&mine[k], sizeof(Info), MPI_BYTE, p.peer[iq[k]], 9200 + kind, comm,
                &rq[np + k]);
    }
    MPI_Waitall(2*np, rq.data(), MPI_STATUSES_IGNORE);
    // NOLINTNEXTLINE(runtime/int)
    p.pbuf = DvceArray1D<unsigned long long>("lay_pbuf", 2*np);   // (both parities)
    p.psig = DvceArray1D<unsigned long long>("lay_psig", np);  // NOLINT(runtime/int)
    p.pslt = DvceArray1D<int>("lay_pslt", np);
    auto hb_ = Kokkos::create_mirror_view(p.pbuf);
    auto hs_ = Kokkos::create_mirror_view(p.psig);
    auto hl_ = Kokkos::create_mirror_view(p.pslt);
    std::vector<int> es(std::max(p.ns, 1), -1), eo(std::max(p.ns, 1), 0);
    for (int k = 0; k < np; ++k) {
      void *b = nullptr, *s = nullptr;
      if (VETG(IpcOpenMemHandle)(&b, theirs[k].b, VETG(IpcMemLazyEnablePeerAccess)) !=
          VETG(Success)) ok = 0;
      if (VETG(IpcOpenMemHandle)(&s, theirs[k].s, VETG(IpcMemLazyEnablePeerAccess)) !=
          VETG(Success)) ok = 0;
      hb_(2*k) = reinterpret_cast<unsigned long long>(b);  // NOLINT(runtime/int)
      // NOLINTNEXTLINE(runtime/int)
      hb_(2*k + 1) = reinterpret_cast<unsigned long long>(static_cast<Real *>(b) +
                                                          theirs[k].hx);
      hs_(k) = reinterpret_cast<unsigned long long>(s);  // NOLINT(runtime/int)
      hl_(k) = theirs[k].slot;
      const int q = iq[k];
      for (int e = 0; e < p.scnt[q]; ++e) {
        es[soff[q] + e] = k;
        eo[soff[q] + e] = theirs[k].off + e;
      }
    }
    (void)VETG(GetLastError)();
    Kokkos::deep_copy(p.pbuf, hb_);
    Kokkos::deep_copy(p.psig, hs_);
    Kokkos::deep_copy(p.pslt, hl_);
    p.eps = DvceArray1D<int>("lay_eps", es.size());
    p.epo = DvceArray1D<int>("lay_epo", eo.size());
    auto he = Kokkos::create_mirror_view(p.eps);
    auto ho = Kokkos::create_mirror_view(p.epo);
    for (std::size_t e = 0; e < es.size(); ++e) {he(e) = es[e]; ho(e) = eo[e];}
    Kokkos::deep_copy(p.eps, he);
    Kokkos::deep_copy(p.epo, ho);
    MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, comm);
  } else {
    MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, comm);
  }
  MPI_Barrier(comm);   // every peer's flags are zero before an exchange
  p.npi = np;
  p.ipc = ok ? 1 : -1;
  if (ok && np > 0 && me == 0) {
    std::cout << "<mesh> layer IPC receive buffer " << 2*p.hx*sizeof(Real)/1.0e9
              << " GB on rank 0 (" << nvx << " channels)" << std::endl;
  }
#else
  (void)nvx;
#endif
}

//----------------------------------------------------------------------------------------
//! \fn void LayerBV::Geometry
//! \brief spherical polar, cubed sphere: the other side's cell volumes and centre angles
//! (kCC) and x1 face areas A and A Rbar / r (sp) or A and the centre (cs) (kFlx), staged
//! once (static mesh)

void LayerBV::Geometry() {
  sp = pmy_pack->pmesh->use_spherical_polar;
  cs = pmy_pack->pmesh->use_cubed_sphere;
  if (!sp && !cs) return;
  const bool csg = cs;
  const int nmb = pmy_pack->nmb_thispack;
  auto vol = pmy_pack->pcoord->volume, a1 = pmy_pack->pcoord->area.x1f;
  auto x2v = pmy_pack->pcoord->x2v, x3v = pmy_pack->pcoord->x3v;
  auto x2f = pmy_pack->pcoord->xx2f;
  const int n3 = vol.extent_int(1), n2 = vol.extent_int(2), n1 = vol.extent_int(3);
  DvceArray5D<Real> g("lay_geo", nmb, 3, n3, n2, n1);
  const int nf = cs ? 3 : 2;
  DvceArray5D<Real> f("lay_gfa", nmb, nf, n3, n2, n1 + 1);
  par_for("lay_geo", DevExeSpace(), 0, nmb - 1, 0, n3 - 1, 0, n2 - 1, 0, n1,
  KOKKOS_LAMBDA(const int m, const int k, const int j, const int i) {
    if (i < n1) {
      g(m,0,k,j,i) = vol(m,k,j,i);
      g(m,1,k,j,i) = x2v(m,j);
      g(m,2,k,j,i) = x3v(m,k);
    }
    f(m,0,k,j,i) = a1(m,k,j,i);
    f(m,1,k,j,i) = csg ? x2v(m,j) : a1(m,k,j,i)*LayRbar(x2f(m,j), x2f(m,j+1));
    if (csg) f(m,2,k,j,i) = x3v(m,k);
  });
  Exchange(kCC, g.data(), 3*n3*n2*n1, n3*n2*n1, 3, n2, n1);
  Exchange(kFlx, f.data(), nf*n3*n2*(n1 + 1), n3*n2*(n1 + 1), nf, n2, n1 + 1);
  if (pol2 && plan[kCC].nr > 0) {   // (beyond a pole: theta -> -theta or 2 pi - theta)
    auto rmv = plan[kCC].rm, rov = plan[kCC].ro, rpv = plan[kCC].rp;
    Real *q = stg[kCC].data();
    const int sz = n3s*n2s*n1s;
    par_for("lay_geopole", DevExeSpace(), 0, plan[kCC].nr - 1,
    KOKKOS_LAMBDA(const int e) {
      if (!rpv(e)) return;
      Real &t = q[(rmv(e)*3 + 1)*sz + rov(e)];
      t = (t < 0.5*M_PI) ? -t : 2.0*M_PI - t;
      q[(rmv(e)*3 + 2)*sz + rov(e)] += M_PI;
    });
  }
  Kokkos::fence();
  sgeo = stg[kCC];
  sfa = stg[kFlx];
  stg[kCC] = DvceArray5D<Real>();
  stg[kFlx] = DvceArray5D<Real>();
  if (pmy_pack->pmhd == nullptr) return;
  // <mhd>: the other side's face areas and interface edge lengths (the field's plans)
  auto &pc = *pmy_pack->pcoord;
  const DvceArray4D<Real> *ga[5] = {&pc.area.x1f, &pc.area.x2f, &pc.area.x3f,
                                    &pc.dxedge.x2e, &pc.dxedge.x3e};
  for (int q = 0; q < 5; ++q) {
    const Kind kq = static_cast<Kind>(kB1 + q);
    const DvceArray4D<Real> &a = *ga[q];
    Exchange(kq, a.data(), a.extent_int(1)*a.extent_int(2)*a.extent_int(3), 0, 1,
             a.extent_int(2), a.extent_int(3));
    Kokkos::fence();
    sfc[q] = stg[kq];
    stg[kq] = DvceArray5D<Real>();
  }
}

//----------------------------------------------------------------------------------------
//! \fn LayerBV::~LayerBV
//! \brief prints the positivity fallbacks of the fine ghost cells (all ranks)

LayerBV::~LayerBV() {
  auto h = Kokkos::create_mirror_view_and_copy(HostMemSpace(), nfb);
  int n = h(0);
#if MPI_PARALLEL_ENABLED
  MPI_Allreduce(MPI_IN_PLACE, &n, 1, MPI_INT, MPI_SUM, comm);
  MPI_Comm_free(&comm);
#endif
  if (global_variable::my_rank == 0) {
    std::cout << "LAYER ghost cells that took the coarse value (positivity): " << n
              << std::endl;
  }
}

//----------------------------------------------------------------------------------------
//! \fn void LayerBV::BuildPlan
//! \brief every element of kind k that some receiver (MeshBlock, side) stages from the
//! other layer, in one global order: this rank sends those it owns and receives its own

void LayerBV::BuildPlan(Kind kind) {
  Mesh *pm = pmy_pack->pmesh;
  auto &id = pm->mb_indcs;
  const int ng = id.ng, nx2 = id.nx2, nx3 = id.nx3, td = pm->three_d ? 1 : 0;
  const int n1c = id.nx1 + 2*ng, n2c = nx2 + 2*ng;
  // which lateral index is a face; source (k, j, i) is encoded on the largest face shape
  // (Exchange re-indexes it with the array's own extents)
  const int s1 = n1c + 1, s2 = n2c + 1;
  const bool f2 = (kind == kB2 || kind == kE3), f3 = (kind == kB3 || kind == kE2);
  const bool conly = (kind == kFlx || kind == kE2 || kind == kE3);
  std::vector<int> off(pm->lay_nrow + 1, 0);
  for (int r = 0; r < pm->lay_nrow; ++r) {
    off[r+1] = off[r] + (pm->nmb_rootx2/pm->lay_f[r])*
                        (td ? pm->nmb_rootx3/pm->lay_f[r] : 1);
  }
  const int me = global_variable::my_rank;
  std::map<int, std::vector<int>> sm, so, rm, ro, rp;
  for (int b = 0; b < pm->nmb_total; ++b) {
    const LogicalLocation &l = pm->lloc_eachmb[b];
    const int rrank = pm->rank_eachmb[b];
    for (int s = 0; s < 2; ++s) {
      int role, t2;
      SideTypes(pm, l.lx1, s, role, t2);
      if (role == 0 || (conly && role == 1)) continue;
      // (cs, the finer side's cells and faces: one past a panel edge, the coarser block's
      // seam ghost, the lateral slope's neighbour)
      const int ex = (pm->use_cubed_sphere && t2 == 1 &&
                      (kind == kCC || kind == kB1 || kind == kB2 || kind == kB3)) ? 1 : 0;
      const int row = l.lx1 + 2*s - 1, fo = pm->lay_f[row];
      const int no2 = pm->mesh_indcs.nx2/fo, no3 = td ? pm->mesh_indcs.nx3/fo : 1;
      const int nb2 = no2/nx2, nb3 = td ? no3/nx3 : 1;
      // the other layer's lateral range of this receiver, its base and the x1 indices
      const int g2 = l.lx2*nx2, g3 = td ? l.lx3*nx3 : 0;
      int a2, e2, a3 = 0, e3 = 0;
      LatRange(t2, g2, nx2, ng, f2, conly, a2, e2);
      if (td) LatRange(t2, g3, nx3, ng, f3, conly, a3, e3);
      const int b2 = a2, b3 = a3;
      if (!td && kind == kE2) e3 = 1;   // (2-D: both x3 faces of the edge)
      int d0 = 0, d1 = ng - 1;
      if (kind == kB1) {
        // (sp, cs: the interface face's A B too)
        d0 = (pm->use_spherical_polar || pm->use_cubed_sphere) ? 0 : 1;
        d1 = ng;
      }
      if (conly) d1 = 0;
      for (int G3 = a3; G3 <= e3; ++G3) {
        int w3 = G3;
        if (td) {
          const int n3 = f3 ? no3 + 1 : no3;
          if (per3) {
            w3 = ((G3 % no3) + no3) % no3;
          } else if (G3 < -ex || G3 >= n3 + ex) {
            continue;
          }
        }
        for (int G2 = a2; G2 <= e2; ++G2) {
          int w2 = G2, v3 = w3, lx3 = 0, k = id.ks + G3;
          const int n2 = f2 ? no2 + 1 : no2;
          // (beyond a pole: the mirror cell or face at phi + pi)
          const bool pole = pol2 && (G2 < 0 || G2 >= n2);
          if (pole) {
            w2 = (G2 < 0) ? (f2 ? -G2 : -1 - G2) : 2*no2 - 1 + (f2 ? 1 : 0) - G2;
            v3 = (w3 + no3/2) % no3;
          } else if (per2) {
            w2 = ((G2 % no2) + no2) % no2;
          } else if (G2 < -ex || G2 >= n2 + ex) {
            continue;
          }
          if (td) {
            lx3 = std::min(v3/nx3, nb3 - 1);
            k = id.ks + v3 - lx3*nx3;
          }
          const int lx2 = std::min(w2/nx2, nb2 - 1);
          const int j = id.js + w2 - lx2*nx2;
          const int src = pm->lay_gid[l.panel*off[pm->lay_nrow] + off[row] + lx3*nb2 +
                                      lx2];
          const int srank = pm->rank_eachmb[src];
          if (srank != me && rrank != me) continue;
          for (int d = d0; d <= d1; ++d) {
            int i;
            if (kind == kFlx || kind == kE2 || kind == kE3) {
              i = (s == 0) ? id.ie + 1 : id.is;
            } else if (kind == kB1) {
              i = (s == 0) ? id.ie + 1 - d : id.is + d;
            } else {
              i = (s == 0) ? id.ie - d : id.is + d;
            }
            if (srank == me) {
              sm[rrank].push_back(src - pm->gids_eachrank[me]);
              so[rrank].push_back((k*s2 + j)*s1 + i);
            }
            if (rrank == me) {
              rm[srank].push_back(2*(b - pm->gids_eachrank[me]) + s);
              ro[srank].push_back(((G3 - b3)*n2s + (G2 - b2))*n1s + d);
              rp[srank].push_back(pole ? 1 : 0);
            }
          }
        }
      }
    }
  }
  Plan &p = plan[kind];
  p.peer.clear(); p.scnt.clear(); p.rcnt.clear();
  for (auto &e : sm) p.peer.push_back(e.first);
  for (auto &e : rm) {if (sm.count(e.first) == 0) p.peer.push_back(e.first);}
  std::sort(p.peer.begin(), p.peer.end());
  std::vector<int> hsm, hso, hrm, hro, hrp;
  for (int q : p.peer) {
    p.scnt.push_back(static_cast<int>(sm[q].size()));
    p.rcnt.push_back(static_cast<int>(rm[q].size()));
    hsm.insert(hsm.end(), sm[q].begin(), sm[q].end());
    hso.insert(hso.end(), so[q].begin(), so[q].end());
    hrm.insert(hrm.end(), rm[q].begin(), rm[q].end());
    hro.insert(hro.end(), ro[q].begin(), ro[q].end());
    hrp.insert(hrp.end(), rp[q].begin(), rp[q].end());
  }
  auto up = [](DvceArray1D<int> &dv, const std::vector<int> &hv, const char *nm) {
    dv = DvceArray1D<int>(std::string(nm), hv.size());
    auto h = Kokkos::create_mirror_view(dv);
    for (std::size_t n = 0; n < hv.size(); ++n) h(n) = hv[n];
    Kokkos::deep_copy(dv, h);
  };
  up(p.sm, hsm, "lay_sm"); up(p.so, hso, "lay_so");
  up(p.rm, hrm, "lay_rm"); up(p.ro, hro, "lay_ro"); up(p.rp, hrp, "lay_rp");
  p.ns = static_cast<int>(hsm.size());
  p.nr = static_cast<int>(hrm.size());
}

//----------------------------------------------------------------------------------------
//! \fn bool LayerBV::Buffers / void Pack / void Post / bool PackCC / void SendCC
//! \brief the parts of Exchange before its wait (see mesh_layers.hpp)

bool LayerBV::Buffers(Kind kind, int nv, int &r0, int &s0, int &nsf) {
  Plan &p = plan[kind];
  const int nmb = pmy_pack->nmb_thispack;
  DvceArray5D<Real> &st = stg[kind];
  // (grown only: the components v < nv of an nvs-wide staging)
  if (st.extent_int(0) != 2*nmb || st.extent_int(1) < nv) {
    st = DvceArray5D<Real>("lay_stg", 2*nmb, nv, n3s, n2s, n1s);
  }
  if (p.sbuf.extent_int(0) < p.ns*nv) p.sbuf = DvceArray1D<Real>("lay_sb", p.ns*nv);
  if (p.rbuf.extent_int(0) < p.nr*nv) p.rbuf = DvceArray1D<Real>("lay_rb", p.nr*nv);
  const int me = global_variable::my_rank;
  // the message to this rank (elements r0 .. r0 + nsf - 1 of the receive list are send
  // elements s0 ..): read from src by the unpack of the posting call, no copy
  r0 = s0 = nsf = 0;
  bool remote = false;
  for (std::size_t q = 0, a = 0, c = 0; q < p.peer.size(); ++q) {
    if (p.peer[q] == me) {
      r0 = static_cast<int>(c);
      s0 = static_cast<int>(a);
      nsf = p.rcnt[q];
      if (p.scnt[q] != nsf) LayFatal("internal: a self message of two lengths");
    } else if (p.scnt[q] + p.rcnt[q] > 0) {
      remote = true;
    }
    a += p.scnt[q];
    c += p.rcnt[q];
  }
  return remote;
}

void LayerBV::Pack(Kind kind, const Real *src, int mstride, int vstride, int nv, int e2,
                   int e1) {
  Plan &p = plan[kind];
  if (p.ns == 0) return;
  auto sb = p.sbuf;
  auto smv = p.sm, sov = p.so;
  const int s1 = pmy_pack->pmesh->mb_indcs.nx1 + 2*pmy_pack->pmesh->mb_indcs.ng + 1;
  const int s2 = (pmy_pack->pmesh->multi_d ? pmy_pack->pmesh->mb_indcs.nx2 +
                  2*pmy_pack->pmesh->mb_indcs.ng : 1) + 1;
  par_for("lay_pack", DevExeSpace(), 0, p.ns - 1, 0, nv - 1,
  KOKKOS_LAMBDA(const int e, const int v) {
    const int o = sov(e), i = o % s1, j = (o/s1) % s2, k = o/(s1*s2);
    sb(e*nv + v) = src[smv(e)*mstride + v*vstride + (k*e2 + j)*e1 + i];
  });
}

void LayerBV::Post(Kind kind, int nv) {
#if MPI_PARALLEL_ENABLED
  Plan &p = plan[kind];
  const int me = global_variable::my_rank;
  int os = 0, orc = 0;
  auto &req = p.req;
  for (std::size_t q = 0; q < p.peer.size(); ++q) {
    const int ns = p.scnt[q]*nv, nr = p.rcnt[q]*nv;
    if (p.peer[q] != me) {
      if (nr > 0) {
        req.emplace_back();
        MPI_Irecv(p.rbuf.data() + orc, nr, MPI_ATHENA_REAL, p.peer[q], 9100 + kind, comm,
                  &req.back());
      }
      if (ns > 0) {
        req.emplace_back();
        MPI_Isend(p.sbuf.data() + os, ns, MPI_ATHENA_REAL, p.peer[q], 9100 + kind, comm,
                  &req.back());
      }
    }
    os += ns;
    orc += nr;
  }
#else
  (void)kind;
  (void)nv;
#endif
}

bool LayerBV::PackCC(const DvceArray5D<Real> &u, const int c0, const int nv) {
  Plan &p = plan[kCC];
  if (cs || p.ipc == 1 || p.st != 0) return false;
  int r0, s0, nsf;
  if (!Buffers(kCC, nv, r0, s0, nsf)) return false;
  const int na = u.extent_int(1), n3 = u.extent_int(2), n2 = u.extent_int(3);
  const int n1 = u.extent_int(4);
  p.esrc = u.data() + static_cast<size_t>(c0)*n3*n2*n1;
  p.env = nv;
  Pack(kCC, p.esrc, na*n3*n2*n1, n3*n2*n1, nv, n2, n1);
  p.st = 3;
  return true;
}

void LayerBV::SendCC() {
  Plan &p = plan[kCC];
  if (p.st != 3) LayFatal("internal: SendCC without PackCC");
  Post(kCC, p.env);
  p.st = 4;
}

//----------------------------------------------------------------------------------------
//! \fn bool LayerBV::Exchange
//! \brief copies the plan's elements of src (flat: m mstride + v vstride + offset) into
//! the staging stg[kind]; wait false: the first call packs and posts, every call returns
//! true once the messages are in and staged (the consumer then resets p.st)

bool LayerBV::Exchange(Kind kind, const Real *src, int mstride, int vstride, int nv,
                       int e2, int e1, const bool wait, const int neg) {
  Plan &p = plan[kind];
  if (p.st == 2 && !wait) return true;
  const bool early = (p.st == 4);   // (PackCC, SendCC)
  if (p.st == 3 || (early && (!wait || src != p.esrc || nv != p.env))) {
    LayFatal("internal: not the exchange that PackCC began");
  }
  if (p.st != 0 && wait && !early) {
    LayFatal("internal: a blocking exchange while one is pending");
  }
  int r0, s0, nsf;   // (the message to this rank)
  const bool remote = Buffers(kind, nv, r0, s0, nsf);
  DvceArray5D<Real> &st = stg[kind];
  const int nvs = st.extent_int(1);
  auto sb = p.sbuf, rb = p.rbuf;
  auto smv = p.sm, sov = p.so, rmv = p.rm, rov = p.ro, rpv = p.rp;
  const bool post = (p.st == 0);
  const int s1 = pmy_pack->pmesh->mb_indcs.nx1 + 2*pmy_pack->pmesh->mb_indcs.ng + 1;
  const int s2 = (pmy_pack->pmesh->multi_d ? pmy_pack->pmesh->mb_indcs.nx2 +
                  2*pmy_pack->pmesh->mb_indcs.ng : 1) + 1;
  // same-node IPC: the records straight into the peers' buffers, flags, a device wait
  // (stream-ordered: no host fence, no MPI)
  const bool ipc = post && remote && p.ipc == 1 && nv <= p.nvx;
  const Real *rbp = rb.data();
  if (ipc) {
    const long long sq = ++p.seq, par = sq & 1;  // NOLINT(runtime/int)
    auto pb = p.pbuf, ps = p.psig;
    auto sl = p.pslt, es = p.eps, eo = p.epo;
    const int npi = p.npi;
    long long *sg = p.isg;  // NOLINT(runtime/int)
    int *er = p.ier;
    if (p.ns > 0) {
      par_for("lay_put", DevExeSpace(), 0, p.ns - 1, 0, nv - 1,
      KOKKOS_LAMBDA(const int e, const int v) {
        const int q = es(e);
        if (q < 0) return;
        const int o = sov(e), i = o % s1, j = (o/s1) % s2, k = o/(s1*s2);
        reinterpret_cast<Real *>(pb(2*q + par))[static_cast<std::size_t>(eo(e))*nv + v] =
            src[smv(e)*mstride + v*vstride + (k*e2 + j)*e1 + i];
      });
    }
    Kokkos::parallel_for("lay_ipc", Kokkos::RangePolicy<>(DevExeSpace(), 0, 1),
    KOKKOS_LAMBDA(const int) {
      ScIpcSetN(ps.data(), sl.data(), npi, sq);
      ScIpcWaitN(sg, npi, sq, er);
    });
    rbp = p.ib + par*p.hx;
#if defined(KOKKOS_ENABLE_CUDA) || defined(KOKKOS_ENABLE_HIP)
    if ((sq & 1023) == 0) {   // (a spin that timed out: stop, never a silent result)
      int h = 0;
      (void)VETG(Memcpy)(&h, p.ier, sizeof(int), VETG(MemcpyDeviceToHost));
      if (h != 0) LayFatal("layer exchange IPC: a spin timed out");
    }
#endif
  }
  if (post && remote && !ipc) {   // (else in flight: packed and posted already)
    Pack(kind, src, mstride, vstride, nv, e2, e1);
    Kokkos::fence();
    Post(kind, nv);
  }
  p.st = 1;
#if MPI_PARALLEL_ENABLED
  auto &req = p.req;
  if (!req.empty()) {
    int done = 1;
    if (wait) {
      MPI_Waitall(static_cast<int>(req.size()), req.data(), MPI_STATUSES_IGNORE);
    } else {
      MPI_Testall(static_cast<int>(req.size()), req.data(), &done, MPI_STATUSES_IGNORE);
    }
    if (!done) {
      // (a later call unpacks: the self message from its copy in rb)
      if (post && nsf > 0) {
        Kokkos::deep_copy(Kokkos::subview(rb, std::make_pair(r0*nv, (r0 + nsf)*nv)),
                          Kokkos::subview(sb, std::make_pair(s0*nv, (s0 + nsf)*nv)));
      }
      return false;
    }
    req.clear();
  }
#endif
  const int sz = n3s*n2s*n1s;
  Real *sp = st.data();
  const bool slf = post || early;   // (the self message straight from src)
  const int rs = slf ? r0 : 0, nd = slf ? nsf : 0;
  if (p.nr > 0) {
    par_for("lay_unpack", DevExeSpace(), 0, p.nr - 1, 0, nv - 1,
    KOKKOS_LAMBDA(const int e, const int v) {
      const bool ng = rpv(e) && v < 31 && ((neg >> v) & 1);
      Real x;
      if (e >= rs && e < rs + nd) {
        const int es = e - rs + s0, o = sov(es), i = o % s1, j = (o/s1) % s2,
                  k = o/(s1*s2);
        x = src[smv(es)*mstride + v*vstride + (k*e2 + j)*e1 + i];
      } else {
        x = rbp[e*nv + v];
      }
      sp[(rmv(e)*nvs + v)*sz + rov(e)] = ng ? -x : x;
    });
  }
  p.st = wait ? 0 : 2;
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn bool LayerBV::FillCC
//! \brief the ghost cells across the interfaces: fine side = minmod-limited lateral
//! prolongation (children at -/+ 1/4 of the coarse width keep the coarse mean), coarse
//! side
//! = mean of the children

bool LayerBV::FillCC(const DvceArray5D<Real> &u, const DvceFaceFld4D<Real> *b, int ien,
                     const DvceArray4D<Real> *phi, const int c0, int nc,
                     const bool slope, const int im, const bool wait, const int ns,
                     const int nd) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int na = u.extent_int(1), n3 = u.extent_int(2), n2 = u.extent_int(3);
  const int n1 = u.extent_int(4);
  if (nc < 0) nc = na - c0;
  const int nv = nc, nsl = (ns < 0) ? nc : ns;
  // (across a pole the tangential pair im + 1, im + 2 changes sign)
  const int neg = (im >= c0 && im + 2 < c0 + nv) ? (6 << (im - c0)) : 0;
  if (!Exchange(kCC, u.data() + static_cast<size_t>(c0)*n3*n2*n1, na*n3*n2*n1, n3*n2*n1,
                nv, n2, n1, wait, neg)) return false;
  plan[kCC].st = 0;
  const int nmb = pmy_pack->nmb_thispack, ng = id.ng, is = id.is, ie = id.ie;
  const int js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  // (across a pole only with the tangential pair known; else the pole is a wall, as
  // <rad_vet>'s polar ghosts)
  const bool td = pmy_pack->pmesh->three_d, p2 = per2 || (pol2 && im >= 0), p3 = per3;
  const int k0 = td ? ks - ng : ks, k1 = td ? ke + ng : ks;
  auto st = stg[kCC];
  auto in = inf.d_view;
  auto cnt = nfb;
  // spherical polar, cubed sphere: the staged geometry, the own cells', m_r's slot (-1:
  // none)
  const bool spg = sp || cs, csg = cs, spo = sp;
  const int vm = (spg && im >= c0 && im + 2 < c0 + nv) ? im - c0 : -1;
  auto pan = pmy_pack->pmb->mb_panel.d_view;
  auto cosc = pmy_pack->pcoord->cos_cell, sinc = pmy_pack->pcoord->sin_cell;
  const auto &ms0 = pmy_pack->pmesh->mesh_size;
  const Real x2a = ms0.x2min, x2b = ms0.x2max, x3a = ms0.x3min, x3b = ms0.x3max;
  auto sg = sgeo;
  auto vol = pmy_pack->pcoord->volume;
  auto x2v = pmy_pack->pcoord->x2v, x3v = pmy_pack->pcoord->x3v;
  auto x1v = pmy_pack->pcoord->x1v, x1f = pmy_pack->pcoord->xx1f;
  auto x2f = pmy_pack->pcoord->xx2f, x3f = pmy_pack->pcoord->xx3f;
  const bool hb = (b != nullptr), hp = (phi != nullptr);
  DvceFaceFld4D<Real> bb = hb ? *b : nob;
  DvceArray4D<Real> ph = hp ? *phi : nophi;
  const int ngf = (nd > 0) ? std::min(nd, ng) : ng;
  // (the ghost layer d fastest: neighbouring threads write neighbouring x1 cells)
  par_for("lay_fillcc", DevExeSpace(), 0, 2*nmb - 1, k0, k1, js - ng, je + ng, 0, ngf - 1,
  KOKKOS_LAMBDA(const int ms, const int k, const int j, const int d) {
    const int role = in(ms, iTyp), t2 = in(ms, iT2);
    if (role == 0) return;
    const int m = ms/2, s = ms - 2*m;
    const int g2 = in(ms, iG2) + j - js, g3 = td ? in(ms, iG3) + k - ks : 0;
    if (!p2 && (g2 < 0 || g2 >= in(ms, iN2))) return;
    if (td && !p3 && (g3 < 0 || g3 >= in(ms, iN3))) return;
    const int i = (s == 0) ? is - 1 - d : ie + 1 + d;
    if (role == 2) {
      // mean of the children along the finer directions, in a fixed order
      const int c2 = (t2 == 2) ? 2 : 1, c3 = (td && t2 == 2) ? 2 : 1;
      const int u2 = c2*g2 - in(ms, iB2), u3 = td ? c3*g3 - in(ms, iB3) : 0;
      if (spg) {   // volume means; the tangential pair keeps the children's L
        Real vs = 0.0, sl[3] = {0.0, 0.0, 0.0}, rh[3], b1[3], b2[3], t[3], cc;
        for (int a3 = 0; a3 < c3; ++a3) {
          for (int a2 = 0; a2 < c2; ++a2) vs += sg(ms,0,u3+a3,u2+a2,d);
        }
        for (int v = 0; v < nv; ++v) {
          Real q = 0.0;
          for (int a3 = 0; a3 < c3; ++a3) {
            for (int a2 = 0; a2 < c2; ++a2) {
              q += sg(ms,0,u3+a3,u2+a2,d)*st(ms,v,u3+a3,u2+a2,d);
            }
          }
          u(m,c0+v,k,j,i) = q/vs;
        }
        if (vm < 0) return;
        for (int a3 = 0; a3 < c3; ++a3) {
          for (int a2 = 0; a2 < c2; ++a2) {
            const int y3 = u3 + a3, y2 = u2 + a2;
            const Real w = sg(ms,0,y3,y2,d);
            LayBasis(csg, pan(m), sg(ms,1,y3,y2,d), sg(ms,2,y3,y2,d), rh, b1, b2, cc);
            hydro::MlatToCart(rh, b1, b2, cc, 0.0, st(ms,vm+1,y3,y2,d),
                              st(ms,vm+2,y3,y2,d), t);
            sl[0] += w*(rh[1]*t[2] - rh[2]*t[1]);
            sl[1] += w*(rh[2]*t[0] - rh[0]*t[2]);
            sl[2] += w*(rh[0]*t[1] - rh[1]*t[0]);
          }
        }
        // the tangential t with V rhat x t = the perpendicular part of sl: (sl x rhat)/V
        LayBasis(csg, pan(m), x2v(m,j), x3v(m,k), rh, b1, b2, cc);
        for (int q = 0; q < 3; ++q) {
          t[q] = (sl[(q+1)%3]*rh[(q+2)%3] - sl[(q+2)%3]*rh[(q+1)%3])/vs;
        }
        Real a1;
        hydro::MlatFromCart(rh, b1, b2, t, a1, u(m,c0+vm+1,k,j,i), u(m,c0+vm+2,k,j,i));
        return;
      }
      const Real w = 1.0/(c2*c3);
      for (int v = 0; v < nv; ++v) {
        Real q = 0.0;
        for (int a3 = 0; a3 < c3; ++a3) {
          for (int a2 = 0; a2 < c2; ++a2) q += st(ms,v,u3+a3,u2+a2,d);
        }
        u(m,c0+v,k,j,i) = w*q;
      }
      return;
    }
    // finer side: the parent and the child's offset (-/+ 1/4) along the coarser
    // directions
    const int fo = (t2 == 1) ? 2 : 1;
    const int no2 = in(ms, iN2)/fo, no3 = td ? in(ms, iN3)/fo : 1;
    const int G2 = (t2 == 1) ? Fd2(g2) : g2, G3 = (td && t2 == 1) ? Fd2(g3) : g3;
    const int t2i = G2 - in(ms, iB2), t3i = td ? G3 - in(ms, iB3) : 0;
    // (cs: at a panel edge the coarse side's seam ghost is staged)
    const bool ok2 = slope && t2 == 1 && (p2 || csg || (G2 >= 1 && G2 + 1 < no2));
    const bool ok3 = slope && td && t2 == 1 && (p3 || csg || (G3 >= 1 && G3 + 1 < no3));
    // (spherical polar: the child's offset from the parent's centroid keeps the volume
    // mean, (1 - V/V_parent along theta)/2)
    Real w2 = !spo ? ((g2 - 2*G2 == 1) ? 0.25 : -0.25)
              : ((g2 - 2*G2 == 1) ? 0.5 : -0.5)*
                (1.0 - (td ? 2.0 : 1.0)*vol(m,k,j,i)/sg(ms,0,t3i,t2i,d));
    Real w3 = (g3 - 2*G3 == 1) ? 0.25 : -0.25;
    if (csg && t2 == 1) {   // (cs: less the children's solid-angle-weighted mean offset)
      Real x[3], y[3], o = 0.0, o2 = 0.0, o3 = 0.0;
      for (int a = 0; a < 3; ++a) {
        x[a] = LeftEdgeX(2*G2 + a, in(ms, iN2), x2a, x2b);
        y[a] = LeftEdgeX(2*G3 + a, in(ms, iN3), x3a, x3b);
      }
      for (int a3 = 0; a3 < 2; ++a3) {
        for (int a2 = 0; a2 < 2; ++a2) {
          const Real q = (LayOmega(x[a2+1], y[a3+1]) - LayOmega(x[a2], y[a3+1])) -
                         (LayOmega(x[a2+1], y[a3]) - LayOmega(x[a2], y[a3]));
          o += q; o2 += (a2 - 0.5)*q; o3 += (a3 - 0.5)*q;
        }
      }
      w2 -= 0.5*o2/o;
      w3 -= 0.5*o3/o;
    }
    for (int v = 0; v < nv; ++v) {
      const Real c = st(ms,v,t3i,t2i,d);
      Real q = c;
      const bool sl = (v < nsl);
      if (ok2 && sl) q += w2*MinMod(c - st(ms,v,t3i,t2i-1,d), st(ms,v,t3i,t2i+1,d) - c);
      if (ok3 && sl) q += w3*MinMod(c - st(ms,v,t3i-1,t2i,d), st(ms,v,t3i+1,t2i,d) - c);
      u(m,c0+v,k,j,i) = q;
    }
    if (ien < 0) return;
    const Real r = u(m,IDN,k,j,i);
    Real e = u(m,ien,k,j,i);
    if (r > 0.0) {
      const Real c = csg ? cosc(m,k,j) : 0.0;   // (cs: g^ab m_a m_b)
      e -= csg ? 0.5*(SQR(u(m,IM1,k,j,i)) + (SQR(u(m,IM2,k,j,i)) + SQR(u(m,IM3,k,j,i)) -
                      2.0*c*u(m,IM2,k,j,i)*u(m,IM3,k,j,i))/(1.0 - c*c))/r
               : 0.5*(SQR(u(m,IM1,k,j,i)) + SQR(u(m,IM2,k,j,i)) + SQR(u(m,IM3,k,j,i)))/r;
    }
    // (spherical polar: the cell field of ConToPrim, the faces weighted to the centroid;
    // cubed sphere: GnomonicEquiangleRaiseVelMHD's)
    auto cw = [&](const Real fl, const Real fr, const Real c, const Real bl,
                  const Real br) {
      return ((fr - c)/(fr - fl))*bl + ((c - fl)/(fr - fl))*br;
    };
    if (hb && csg) {
      e -= CsEmagFace(cw(x1f(m,i), x1f(m,i+1), x1v(m,i), bb.x1f(m,k,j,i),
                         bb.x1f(m,k,j,i+1)),
                     0.5*(bb.x2f(m,k,j,i) + bb.x2f(m,k,j+1,i)),
                     0.5*(bb.x3f(m,k,j,i) + bb.x3f(m,k+1,j,i)), cosc(m,k,j), sinc(m,k,j));
    } else if (hb && spg) {
      const Real q1 = cw(x1f(m,i), x1f(m,i+1), x1v(m,i), bb.x1f(m,k,j,i),
                         bb.x1f(m,k,j,i+1));
      const Real q2 = cw(x2f(m,j), x2f(m,j+1), x2v(m,j), bb.x2f(m,k,j,i),
                         bb.x2f(m,k,j+1,i));
      const Real q3 = cw(x3f(m,k), x3f(m,k+1), x3v(m,k), bb.x3f(m,k,j,i),
                         bb.x3f(m,k+1,j,i));
      e -= 0.5*(SQR(q1) + SQR(q2) + SQR(q3));
    } else if (hb) {
      e -= 0.125*(SQR(bb.x1f(m,k,j,i) + bb.x1f(m,k,j,i+1)) +
                  SQR(bb.x2f(m,k,j,i) + bb.x2f(m,k,j+1,i)) +
                  SQR(bb.x3f(m,k,j,i) + bb.x3f(m,k+1,j,i)));
    }
    if (hp) e -= r*ph(m,k,j,i);
    if (r > 0.0 && e > 0.0) return;
    for (int v = 0; v < nv; ++v) u(m,c0+v,k,j,i) = st(ms,v,t3i,t2i,d);
    Kokkos::atomic_add(&cnt(0), 1);
  });
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn bool LayerBV::FixFlux
//! \brief the coarse interface faces' x1 fluxes = mean of the fine sub-face fluxes

bool LayerBV::FixFlux(const DvceArray5D<Real> &flx, const int c0, int nc,
                      const int im, const bool wait) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int na = flx.extent_int(1), n3 = flx.extent_int(2), n2 = flx.extent_int(3);
  const int n1 = flx.extent_int(4);
  if (nc < 0) nc = na - c0;
  const int nv = nc;
  if (!Exchange(kFlx, flx.data() + static_cast<size_t>(c0)*n3*n2*n1, na*n3*n2*n1,
                n3*n2*n1, nv, n2, n1, wait)) return false;
  plan[kFlx].st = 0;
  const int nmb = pmy_pack->nmb_thispack, is = id.is, ie = id.ie, js = id.js;
  const int ks = id.ks;
  const bool td = pmy_pack->pmesh->three_d;
  auto st = stg[kFlx];
  auto in = inf.d_view;
  // spherical polar: sum A_f F_f / A_c, m_phi (slot ip) sum A_f Rbar_f F_f / (A_c Rbar_c)
  const bool spg = sp, csg = cs;
  const int ip = (sp && im >= 0) ? im + 2 : -1;
  // cubed sphere: sum A_f F_f / A_c; the covariant pair (slots jm, jm + 1) from the
  // children's Cartesian sum, tangential to the coarse rhat, with the zonal part that
  // keeps the L_z flux A r (rhat x F)_z (HydroAmTorque's radial faces)
  const int jm = (cs && im >= 0 && im + 1 >= c0 && im + 2 < c0 + nv) ? im + 1 - c0 : -1;
  auto pan = pmy_pack->pmb->mb_panel.d_view;
  auto x2v = pmy_pack->pcoord->x2v, x3v = pmy_pack->pcoord->x3v;
  auto sf = sfa;
  auto a1 = pmy_pack->pcoord->area.x1f;
  auto x2f = pmy_pack->pcoord->xx2f;
  par_for("lay_fixflx", DevExeSpace(), 0, 2*nmb - 1, 0, nv - 1, ks, id.ke, js, id.je,
  KOKKOS_LAMBDA(const int ms, const int v, const int k, const int j) {
    if (in(ms, iTyp) != 2) return;
    const int m = ms/2, i = (ms - 2*m == 0) ? is : ie + 1;
    if (in(ms, iT2) == 0) {   // the same lateral cells: the finer x1 side's flux
      flx(m,c0+v,k,j,i) = st(ms,v,td ? k - ks : 0,j - js,0);
      return;
    }
    const int t2 = 2*(j - js), t3 = td ? 2*(k - ks) : 0;
    if (csg && jm >= 0 && v == jm + 1) return;   // (with slot jm)
    if (csg && v == jm) {
      Real S[3] = {0.0, 0.0, 0.0}, L = 0.0, rh[3], b1[3], b2[3], t[3], cc;
      for (int a3 = 0; a3 < 2; ++a3) {
        for (int a2 = 0; a2 < 2; ++a2) {
          const int y3 = t3 + a3, y2 = t2 + a2;
          const Real af = sf(ms,0,y3,y2,0);
          LayBasis(true, pan(m), sf(ms,1,y3,y2,0), sf(ms,2,y3,y2,0), rh, b1, b2, cc);
          hydro::MlatToCart(rh, b1, b2, cc, 0.0, st(ms,v,y3,y2,0), st(ms,v+1,y3,y2,0), t);
          for (int q = 0; q < 3; ++q) S[q] += af*t[q];
          L += af*(rh[0]*t[1] - rh[1]*t[0]);
        }
      }
      LayBasis(true, pan(m), x2v(m,j), x3v(m,k), rh, b1, b2, cc);
      const Real ia = 1.0/a1(m,k,j,i), sr = S[0]*rh[0] + S[1]*rh[1] + S[2]*rh[2];
      for (int q = 0; q < 3; ++q) t[q] = (S[q] - sr*rh[q])*ia;
      const Real p2 = rh[0]*rh[0] + rh[1]*rh[1];
      if (p2 > 0.0) {
        const Real lam = (L*ia - (rh[0]*t[1] - rh[1]*t[0]))/p2;
        t[0] -= lam*rh[1];
        t[1] += lam*rh[0];
      }
      Real a0;
      hydro::MlatFromCart(rh, b1, b2, t, a0, flx(m,c0+v,k,j,i), flx(m,c0+v+1,k,j,i));
      return;
    }
    if (csg) {
      Real s = 0.0;
      for (int a3 = 0; a3 < 2; ++a3) {
        for (int a2 = 0; a2 < 2; ++a2) s += sf(ms,0,t3+a3,t2+a2,0)*st(ms,v,t3+a3,t2+a2,0);
      }
      flx(m,c0+v,k,j,i) = s/a1(m,k,j,i);
      return;
    }
    if (spg) {
      const int q = (c0 + v == ip) ? 1 : 0;
      Real s = 0.0;
      for (int a3 = 0; a3 < (td ? 2 : 1); ++a3) {
        for (int a2 = 0; a2 < 2; ++a2) s += sf(ms,q,t3+a3,t2+a2,0)*st(ms,v,t3+a3,t2+a2,0);
      }
      flx(m,c0+v,k,j,i) = s/(q ? a1(m,k,j,i)*LayRbar(x2f(m,j), x2f(m,j+1)) : a1(m,k,j,i));
      return;
    }
    flx(m,c0+v,k,j,i) = td ? 0.25*((st(ms,v,t3,t2,0) + st(ms,v,t3,t2+1,0)) +
                                (st(ms,v,t3+1,t2,0) + st(ms,v,t3+1,t2+1,0)))
                        : 0.5*(st(ms,v,0,t2,0) + st(ms,v,0,t2+1,0));
  });
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn bool LayerBV::FixEMF
//! \brief the coarse interface edges' E2, E3 = mean of the fine edges on them (line
//! means; spherical polar: L_c E_c = sum L_f E_f with the edge lengths L)

bool LayerBV::FixEMF(const DvceEdgeFld4D<Real> &e, const bool wait) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  const int nmb = pmy_pack->nmb_thispack, is = id.is, ie = id.ie, js = id.js;
  const int je = id.je, ks = id.ks, ke = id.ke;
  const bool td = pmy_pack->pmesh->three_d;
  auto ex4 = [&](Kind k, const DvceArray4D<Real> &a) {
    return Exchange(k, a.data(), a.extent_int(1)*a.extent_int(2)*a.extent_int(3), 0, 1,
                    a.extent_int(2), a.extent_int(3), wait);
  };
  const bool in2 = ex4(kE2, e.x2e), in3 = ex4(kE3, e.x3e);
  if (!(in2 && in3)) return false;
  plan[kE2].st = plan[kE3].st = 0;
  auto s2 = stg[kE2], s3 = stg[kE3];
  auto in = inf.d_view;
  auto e2 = e.x2e, e3 = e.x3e;
  const bool spg = sp || cs;
  auto l2 = sfc[3], l3 = sfc[4];
  auto d2 = pmy_pack->pcoord->dxedge.x2e, d3 = pmy_pack->pcoord->dxedge.x3e;
  par_for("lay_fixe2", DevExeSpace(), 0, 2*nmb - 1, ks, td ? ke + 1 : ks + 1, js, je,
  KOKKOS_LAMBDA(const int ms, const int k, const int j) {
    if (in(ms, iTyp) != 2) return;
    const int m = ms/2, i = (ms - 2*m == 0) ? is : ie + 1;
    if (in(ms, iT2) == 0) {e2(m,k,j,i) = s2(ms,0,k - ks,j - js,0); return;}
    const int t2 = 2*(j - js), t3 = td ? 2*(k - ks) : k - ks;
    e2(m,k,j,i) = spg ? (l2(ms,0,t3,t2,0)*s2(ms,0,t3,t2,0) +
                         l2(ms,0,t3,t2+1,0)*s2(ms,0,t3,t2+1,0))/d2(m,k,j,i)
                      : 0.5*(s2(ms,0,t3,t2,0) + s2(ms,0,t3,t2+1,0));
  });
  par_for("lay_fixe3", DevExeSpace(), 0, 2*nmb - 1, ks, ke, js, je + 1,
  KOKKOS_LAMBDA(const int ms, const int k, const int j) {
    if (in(ms, iTyp) != 2) return;
    const int m = ms/2, i = (ms - 2*m == 0) ? is : ie + 1;
    if (in(ms, iT2) == 0) {e3(m,k,j,i) = s3(ms,0,k - ks,j - js,0); return;}
    const int t2 = 2*(j - js), t3 = td ? 2*(k - ks) : 0;
    if (spg) {
      e3(m,k,j,i) = LayDiv(l3(ms,0,t3,t2,0)*s3(ms,0,t3,t2,0) +
                           (td ? l3(ms,0,t3+1,t2,0)*s3(ms,0,t3+1,t2,0) : 0.0),
                           d3(m,k,j,i));
      return;
    }
    e3(m,k,j,i) = td ? 0.5*(s3(ms,0,t3,t2,0) + s3(ms,0,t3+1,t2,0)) : s3(ms,0,0,t2,0);
  });
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn bool LayerBV::FillFC
//! \brief the ghost face field across the interfaces. Coarse side: face means of the
//! children. Fine side, per coarse parent cell (c2 x c3 children, c = 1 or 2; x1 slot by
//! slot, the ghost's own x1 width):
//! 1. the children's faces on the parent's faces: minmod-limited, mean-preserving
//! prolongation along the refined tangential directions; the interface face is the fine
//! block's own;
//! 2. with c2 = 2, the interior x2 / x3 faces solve div B = 0 in the 2 x 2 children
//! (rank 3; the free mode: the interior x2 face's x3 variation = the mean of the
//! parent's x2 faces'),
//! so every ghost cell is divergence-free.  Spherical polar, cubed sphere: the coarse
//! side's means are area-weighted; the fine side solves 3. in A B (own areas; a child
//! outside the arrays takes the nearest cell's area, it is not written), each parent
//! face's children summing to the coarse face's A B (one child takes the rest, one
//! outside the arrays if any, so the fine block's own interface faces are kept):
//! sum A B = 0 in every written ghost cell.

bool LayerBV::FillFC(const DvceFaceFld4D<Real> &b, const bool wait) {
  auto &id = pmy_pack->pmesh->mb_indcs;
  auto ex4 = [&](Kind k, const DvceArray4D<Real> &a) {
    return Exchange(k, a.data(), a.extent_int(1)*a.extent_int(2)*a.extent_int(3), 0, 1,
                    a.extent_int(2), a.extent_int(3), wait, (k == kB1) ? 0 : 1);
  };
  const bool in1 = ex4(kB1, b.x1f), in2 = ex4(kB2, b.x2f), in3 = ex4(kB3, b.x3f);
  if (!(in1 && in2 && in3)) return false;
  plan[kB1].st = plan[kB2].st = plan[kB3].st = 0;
  const int nmb = pmy_pack->nmb_thispack, ng = id.ng, is = id.is, ie = id.ie;
  const int js = id.js, je = id.je, ks = id.ks, ke = id.ke;
  const int nx2 = id.nx2, nx3 = id.nx3;
  const bool td = pmy_pack->pmesh->three_d, p2 = per2 || pol2, p3 = per3;
  const int k0 = td ? ks - ng : ks, k1 = td ? ke + ng : ks;
  auto s1 = stg[kB1], s2 = stg[kB2], s3 = stg[kB3];
  auto in = inf.d_view;
  auto b1 = b.x1f, b2 = b.x2f, b3 = b.x3f;
  // spherical polar, cubed sphere: the other side's face areas f1 .. f3 and the own
  // ar1 .. ar3
  const bool spg = sp || cs, csg = cs;
  auto f1 = sfc[0], f2 = sfc[1], f3 = sfc[2];
  auto ar1 = pmy_pack->pcoord->area.x1f, ar2 = pmy_pack->pcoord->area.x2f;
  auto ar3 = pmy_pack->pcoord->area.x3f;
  auto &size = pmy_pack->pmb->mb_size;
  const bool cx1 = pmy_pack->pmesh->cart_str1;   // (Cartesian: the x1 widths)
  auto xf1 = pmy_pack->pcoord->xx1f;
  // x1 face / cell index at distance e from the interface on side s
  auto xf = KOKKOS_LAMBDA(const int s, const int e) {
    return (s == 0) ? is - e : ie + 1 + e;
  };
  auto xc = KOKKOS_LAMBDA(const int s, const int e) {
    return (s == 0) ? is - 1 - e : ie + 1 + e;
  };
  // coarse side: face means over the children
  par_for("lay_fc1c", DevExeSpace(), 0, 2*nmb - 1, 1, ng, k0, k1, js - ng, je + ng,
  KOKKOS_LAMBDA(const int ms, const int d, const int k, const int j) {
    if (in(ms, iTyp) != 2) return;
    const int m = ms/2, s = ms - 2*m, t2 = in(ms, iT2);
    const int g2 = in(ms, iG2) + j - js, g3 = td ? in(ms, iG3) + k - ks : 0;
    if ((!p2 && (g2 < 0 || g2 >= in(ms, iN2))) ||
        (td && !p3 && (g3 < 0 || g3 >= in(ms, iN3)))) return;
    const int c2 = (t2 == 2) ? 2 : 1, c3 = (td && t2 == 2) ? 2 : 1;
    const int u2 = c2*g2 - in(ms, iB2), u3 = td ? c3*g3 - in(ms, iB3) : 0;
    Real q = 0.0;
    for (int a3 = 0; a3 < c3; ++a3) {
      for (int a2 = 0; a2 < c2; ++a2) {
        q += (spg ? f1(ms,0,u3+a3,u2+a2,d) : 1.0)*s1(ms,0,u3+a3,u2+a2,d);
      }
    }
    b1(m,k,j,xf(s, d)) = spg ? q/ar1(m,k,j,xf(s, d)) : q/(c2*c3);
  });
  par_for("lay_fc2c", DevExeSpace(), 0, 2*nmb - 1, 0, ng - 1, k0, k1, js - ng,
          je + ng + 1,
  KOKKOS_LAMBDA(const int ms, const int d, const int k, const int j) {
    if (in(ms, iTyp) != 2) return;
    const int m = ms/2, s = ms - 2*m, t2 = in(ms, iT2);
    const int g2 = in(ms, iG2) + j - js, g3 = td ? in(ms, iG3) + k - ks : 0;
    if ((!p2 && (g2 < 0 || g2 > in(ms, iN2))) ||
        (td && !p3 && (g3 < 0 || g3 >= in(ms, iN3)))) return;
    const int c2 = (t2 == 2) ? 2 : 1, c3 = (td && t2 == 2) ? 2 : 1;
    const int u2 = c2*g2 - in(ms, iB2), u3 = td ? c3*g3 - in(ms, iB3) : 0;
    Real q = 0.0;
    for (int a3 = 0; a3 < c3; ++a3) {
      q += (spg ? f2(ms,0,u3+a3,u2,d) : 1.0)*s2(ms,0,u3+a3,u2,d);
    }
    b2(m,k,j,xc(s, d)) = spg ? LayDiv(q, ar2(m,k,j,xc(s, d))) : q/c3;
  });
  par_for("lay_fc3c", DevExeSpace(), 0, 2*nmb - 1, 0, ng - 1, k0, td ? k1 + 1 : ks + 1,
          js - ng, je + ng,
  KOKKOS_LAMBDA(const int ms, const int d, const int k, const int j) {
    if (in(ms, iTyp) != 2) return;
    const int m = ms/2, s = ms - 2*m, t2 = in(ms, iT2);
    const int g2 = in(ms, iG2) + j - js, g3 = td ? in(ms, iG3) + k - ks : 0;
    if ((!p2 && (g2 < 0 || g2 >= in(ms, iN2))) ||
        (td && !p3 && (g3 < 0 || g3 > in(ms, iN3)))) return;
    const int c2 = (t2 == 2) ? 2 : 1, c3 = (td && t2 == 2) ? 2 : 1;
    const int u2 = c2*g2 - in(ms, iB2), u3 = td ? c3*g3 - in(ms, iB3) : 0;
    Real q = 0.0;
    for (int a2 = 0; a2 < c2; ++a2) {
      q += (spg ? f3(ms,0,u3,u2+a2,d) : 1.0)*s3(ms,0,u3,u2+a2,d);
    }
    b3(m,k,j,xc(s, d)) = spg ? q/ar3(m,k,j,xc(s, d)) : q/c2;
  });
  // fine side: per coarse parent (D, G3, G2)
  const int nD = ng, nJ = nx2 + 2*ng, nK = td ? nx3 + 2*ng : 1;
  par_for("lay_fcf", DevExeSpace(), 0, 2*nmb - 1, 0, nD - 1, 0, nK - 1, 0, nJ - 1,
  KOKKOS_LAMBDA(const int ms, const int D, const int K, const int J) {
    if (in(ms, iTyp) != 1) return;
    const int m = ms/2, s = ms - 2*m, t2 = in(ms, iT2);
    const int c2 = (t2 == 1) ? 2 : 1, c3 = (td && t2 == 1) ? 2 : 1;
    const int g02 = in(ms, iG2), g03 = in(ms, iG3);
    const int no2 = in(ms, iN2)/c2, no3 = td ? in(ms, iN3)/c3 : 1;
    const int G2 = Fd2(g02 - ng)*(c2 - 1) + (2 - c2)*(g02 - ng) + J;
    const int G3 = td ? Fd2(g03 - ng)*(c3 - 1) + (2 - c3)*(g03 - ng) + K : 0;
    if (c2 == 2 && J > Fd2(g02 + nx2 + ng - 1) - Fd2(g02 - ng)) return;
    if (td && c3 == 2 && K > Fd2(g03 + nx3 + ng - 1) - Fd2(g03 - ng)) return;
    if (!p2 && (G2 < 0 || G2 >= no2)) return;
    if (td && !p3 && (G3 < 0 || G3 >= no3)) return;
    const int t2i = G2 - in(ms, iB2), t3i = td ? G3 - in(ms, iB3) : 0;
    // (cs: at a panel edge the coarse side's seam ghost faces are staged)
    const bool ok2 = c2 == 2 && (p2 || csg || (G2 >= 1 && G2 + 1 < no2));
    const bool ok3 = c3 == 2 && (p3 || csg || (G3 >= 1 && G3 + 1 < no3));
    const Real sg = (s == 0) ? -1.0 : 1.0;     // B1 along the distance from the interface
    // (the ghost cell's own x1 width: the other layer's across an x1 2:1)
    const Real h1 = cx1 ? xf1(m,xc(s, D) + 1) - xf1(m,xc(s, D)) : size.d_view(m).dx1;
    const Real h2 = size.d_view(m).dx2, h3 = size.d_view(m).dx3;
    const int jc0 = js + c2*G2 - g02, kc0 = ks + (td ? c3*G3 - g03 : 0);
    const int iif = xf(s, 0);
    auto wv = [](const int a) {return a ? 0.25 : -0.25;};
    // B1 (along the distance) on the parent's x1 face at coarse distance E, child
    // (a2, a3)
    auto pb1 = [&](const int E, const int a2, const int a3) {
      if (E == 0) {
        const int jj = jc0 + a2, kk = kc0 + a3;
        if (jj >= 0 && jj < b1.extent_int(2) && kk >= 0 && kk < b1.extent_int(1)) {
          return sg*b1(m,kk,jj,iif);
        }
      }
      const int e = (E == 0) ? 1 : E;
      const Real v0 = s1(ms,0,t3i,t2i,e);
      Real q = v0;
      if (ok2) q += wv(a2)*MinMod(v0 - s1(ms,0,t3i,t2i-1,e), s1(ms,0,t3i,t2i+1,e) - v0);
      if (ok3) q += wv(a3)*MinMod(v0 - s1(ms,0,t3i-1,t2i,e), s1(ms,0,t3i+1,t2i,e) - v0);
      return sg*q;
    };
    // parent faces' children: L2/U2 (x2 faces lower / upper) [a3], L3/U3 [a2]
    Real L2[2], U2[2], L3[2], U3[2], bi[2][2][2], I2[2], I3[2];
    for (int q = 0; q < 2; ++q) {
      const Real v0 = s2(ms,0,t3i,t2i+q,D);
      const Real sl3 = ok3 ? MinMod(v0 - s2(ms,0,t3i-1,t2i+q,D),
                                    s2(ms,0,t3i+1,t2i+q,D) - v0) : 0.0;
      for (int a3 = 0; a3 < 2; ++a3) (q ? U2 : L2)[a3] = v0 + wv(a3)*sl3;
    }
    for (int q = 0; q < 2; ++q) {
      const int tq = td ? t3i + q : 0;
      const Real v0 = s3(ms,0,tq,t2i,D);
      const Real sl2 = ok2 ? MinMod(v0 - s3(ms,0,tq,t2i-1,D),
                                    s3(ms,0,tq,t2i+1,D) - v0) : 0.0;
      for (int a2 = 0; a2 < 2; ++a2) (q ? U3 : L3)[a2] = v0 + wv(a2)*sl2;
    }
    // B1 (along the distance) on the children's x1 faces: bi[f][a2][a3], f = 0 inner,
    // 1 outer
    for (int a3 = 0; a3 < c3; ++a3) {
      for (int a2 = 0; a2 < c2; ++a2) {
        bi[0][a2][a3] = pb1(D, a2, a3);
        bi[1][a2][a3] = pb1(D + 1, a2, a3);
      }
    }
    // spherical polar: the children's A B (cl: the nearest index inside the arrays)
    auto cl = [](const int a, const int n) {return (a < 0) ? 0 : ((a < n) ? a : n - 1);};
    auto A1 = [&](const int kk, const int jj, const int ii) {
      return ar1(m,cl(kk, ar1.extent_int(1)),cl(jj, ar1.extent_int(2)),ii);
    };
    auto A2 = [&](const int kk, const int jj) {
      return ar2(m,cl(kk, ar2.extent_int(1)),cl(jj, ar2.extent_int(2)),xc(s, D));
    };
    auto A3 = [&](const int kk, const int jj) {
      return ar3(m,cl(kk, ar3.extent_int(1)),cl(jj, ar3.extent_int(2)),xc(s, D));
    };
    if (spg) {
      // the child that takes the rest: one outside the arrays (upper, r = 1), else 0
      const int r2 = (jc0 + 1 >= ar1.extent_int(2)) ? 1 : 0;
      const int r3 = (td && kc0 + 1 >= ar1.extent_int(1)) ? 1 : 0;
      for (int e = 0; e < 2; ++e) {   // x1 faces: inner, outer
        Real r = sg*f1(ms,0,t3i,t2i,D+e)*s1(ms,0,t3i,t2i,D+e);
        for (int a3 = 0; a3 < c3; ++a3) {
          for (int a2 = 0; a2 < c2; ++a2) {
            if (a2 == r2 && a3 == r3) continue;
            bi[e][a2][a3] *= A1(kc0 + a3, jc0 + a2, xf(s, D + e));
            r -= bi[e][a2][a3];
          }
        }
        bi[e][r2][r3] = r;
      }
      for (int q = 0; q < 2; ++q) {   // x2 faces: lower, upper
        Real (&X)[2] = q ? U2 : L2;
        Real r = f2(ms,0,t3i,t2i+q,D)*s2(ms,0,t3i,t2i+q,D);
        for (int a3 = 0; a3 < c3; ++a3) {
          if (a3 == r3) continue;
          X[a3] *= A2(kc0 + a3, jc0 + c2*q);
          r -= X[a3];
        }
        X[r3] = r;
      }
      for (int q = 0; q < 2 && td; ++q) {   // x3 faces: lower, upper
        Real (&X)[2] = q ? U3 : L3;
        Real r = f3(ms,0,t3i+q,t2i,D)*s3(ms,0,t3i+q,t2i,D);
        for (int a2 = 0; a2 < c2; ++a2) {
          if (a2 == r2) continue;
          X[a2] *= A3(kc0 + c3*q, jc0 + a2);
          r -= X[a2];
        }
        X[r2] = r;
      }
    }
    ProlongFCInteriorWidths(c2, c3, td, spg ? 1.0 : h1, spg ? 1.0 : h2, spg ? 1.0 : h3,
                            L2, U2, L3, U3, bi, I2, I3);
    for (int a = 0; a < 2 && spg; ++a) {   // back to B
      for (int a3 = 0; a3 < c3; ++a3) bi[1][a][a3] /= A1(kc0 + a3, jc0 + a, xf(s, D + 1));
      L2[a] = LayDiv(L2[a], A2(kc0 + a, jc0));
      I2[a] /= A2(kc0 + a, jc0 + 1);
      U2[a] = LayDiv(U2[a], A2(kc0 + a, jc0 + c2));
      if (!td) continue;
      L3[a] /= A3(kc0, jc0 + a);
      I3[a] /= A3(kc0 + 1, jc0 + a);
      U3[a] /= A3(kc0 + c3, jc0 + a);
    }
    // writes (children inside the ghost range and the domain)
    const int N2 = in(ms, iN2), N3 = in(ms, iN3);
    auto okc2 = [&](const int jj) {
      const int g = g02 + jj - js;
      return jj >= js - ng && jj <= je + ng && (p2 || (g >= 0 && g < N2));
    };
    auto okf2 = [&](const int jj) {
      const int g = g02 + jj - js;
      return jj >= js - ng && jj <= je + ng + 1 && (p2 || (g >= 0 && g <= N2));
    };
    auto okc3 = [&](const int kk) {
      const int g = g03 + kk - ks;
      return !td || (kk >= ks - ng && kk <= ke + ng && (p3 || (g >= 0 && g < N3)));
    };
    auto okf3 = [&](const int kk) {
      const int g = g03 + kk - ks;
      return td && kk >= ks - ng && kk <= ke + ng + 1 && (p3 || (g >= 0 && g <= N3));
    };
    {
      const int ic = xc(s, D), io = xf(s, D + 1);
      for (int a3 = 0; a3 < c3; ++a3) {
        const int kk = kc0 + a3;
        if (!okc3(kk)) continue;
        for (int a2 = 0; a2 < c2; ++a2) {
          if (okc2(jc0 + a2)) b1(m,kk,jc0+a2,io) = sg*bi[1][a2][a3];
        }
        if (c2 == 2) {
          const Real f2[3] = {L2[a3], I2[a3], U2[a3]};
          for (int q = 0; q < 3; ++q) {
            if (okf2(jc0 + q)) b2(m,kk,jc0+q,ic) = f2[q];
          }
        } else {
          if (okf2(jc0)) b2(m,kk,jc0,ic) = L2[a3];
          if (okf2(jc0 + 1)) b2(m,kk,jc0+1,ic) = U2[a3];
        }
      }
      for (int a2 = 0; a2 < c2; ++a2) {
        const int jj = jc0 + a2;
        if (!okc2(jj)) continue;
        if (td) {
          if (c3 == 2) {
            const Real f3[3] = {L3[a2], I3[a2], U3[a2]};
            for (int q = 0; q < 3; ++q) {
              if (okf3(kc0 + q)) b3(m,kc0+q,jj,ic) = f3[q];
            }
          } else {
            if (okf3(kc0)) b3(m,kc0,jj,ic) = L3[a2];
            if (okf3(kc0 + 1)) b3(m,kc0+1,jj,ic) = U3[a2];
          }
        } else {
          b3(m,ks,jj,ic) = L3[a2];
          b3(m,ks+1,jj,ic) = L3[a2];
        }
      }
    }
  });
  return true;
}

//----------------------------------------------------------------------------------------
//! \fn void LayerBV::SeamCorners
//! \brief the cubed sphere's seam x interface corners (mesh_layers.hpp)

void LayerBV::SeamCorners(MeshBoundaryValuesCC *bc, DvceArray5D<Real> &u,
                          DvceArray5D<Real> &cu, MeshBoundaryValuesFC *bf,
                          DvceFaceFld4D<Real> *b, DvceFaceFld4D<Real> *cb) {
  if (bc != nullptr) {
    (void) bc->InitRecv(u.extent_int(1));
    while (bc->PackAndSendCC(u, cu) != TaskStatus::complete) {}
    while (bc->RecvAndUnpackCC(u, cu) != TaskStatus::complete) {}
    while (bc->ClearSend() != TaskStatus::complete) {}
    while (bc->ClearRecv() != TaskStatus::complete) {}
  }
  if (bf != nullptr) {
    (void) bf->InitRecv(3);
    while (bf->PackAndSendFC(*b, *cb) != TaskStatus::complete) {}
    while (bf->RecvAndUnpackFC(*b, *cb) != TaskStatus::complete) {}
    while (bf->ClearSend() != TaskStatus::complete) {}
    while (bf->ClearRecv() != TaskStatus::complete) {}
  }
}
