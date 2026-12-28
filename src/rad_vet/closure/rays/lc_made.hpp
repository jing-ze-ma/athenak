#ifndef RAD_VET_CLOSURE_RAYS_LC_MADE_HPP_
#define RAD_VET_CLOSURE_RAYS_LC_MADE_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_made.hpp
//! \brief what the steps of LcSetup hand on to each other on the host (LcMade)

#include <vector>

#include "athena.hpp"
#include "rad_vet/closure/rays/lc_box.hpp"
#include "rad_vet/closure/rays/lc_data.hpp"
#include "rad_vet/closure/rays/lc_geo.hpp"

namespace radvet {

struct LcMade {
  // the mesh (LcSetMesh): cubed sphere, box, one cell along x3
  bool cub = false, box = false, flat = false;
  int wt[2] = {0, 0};           // a sphere's theta ends: 0 periodic, 1 mirror, 2 pole
  int nsh = 0;                  // its shells; from the base up n1, by n2 by n3f cells
  int n1 = 0, n2 = 0, n3f = 0;  //   of the finest layer
  int n3 = 0, fm = 1;           // the lanes; the coarsest layer's factor
  int nop = 0;                  // open sums of the tree
  std::vector<Real> rfa;        // the radial faces of all shells
  // the lines (LcSetStarts to LcSetLines): where they start, the mesh they cross
  lc::Starts rg;
  lc::Mesh M;
  lc::MeshCs Mc;
  lc::MeshBox Mb;
  int nth = 1;                  // threads
  std::vector<lc::Line> all;
  // the slots (LcSetSlots), the rows' and the frames' number, a layer's first frame
  std::vector<LcSlt> sl;
  std::vector<int> fr, lof;
  int nrw = 0, nro = 0;
  // this rank's (LcSetOwn): leaves lf0 .. + nlf, lines la .. + nl, crossings no .. ns
  std::vector<int> lf;
  int lf0 = 0, nlf = 0, la = 0, nl = 0, no = 0;
  size_t nsg = 0, nw = 0, ns = 0;
  lc::Set S;
  // the cells' volume by the lines and the true one, the ratio's range (LcSetVolumes)
  std::vector<double> vs, vt;
  double r0 = 1.0e300, r1 = 0.0;
  // the crossings (LcSetCrossings): the lines' deepest ones, the exits' places
  std::vector<int> tu, tv;
  DvceArray1D<LcSeg>::HostMirror sg;
  std::vector<unsigned> off;
  size_t mxs = 0;
  // (x3 of one cell: no layers there)
  int F3(const int f) const {return flat ? 1 : f;}
};

// the slot of crossing g
inline int Cid(const LcData &D, const lc::Seg &g) {return D.hs[g.i].c0 + g.j;}

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_LC_MADE_HPP_
