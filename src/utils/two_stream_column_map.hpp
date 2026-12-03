#ifndef UTILS_TWO_STREAM_COLUMN_MAP_HPP_
#define UTILS_TWO_STREAM_COLUMN_MAP_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file two_stream_column_map.hpp
//! \brief the radial columns of the two-stream RT across MeshBlock rows along x1.
//!
//! A radial line of a MeshBlock's cell (k, j) runs through one MeshBlock of every x1 root
//! row of its panel.  On a layered mesh (<mesh>/layer_f) the rows have their own lateral
//! factor f: in a coarser row the line sits inside one cell, in a finer row it covers
//! (f_own/f_row)^2 cells.  Gather hands every MeshBlock the per-cell records of all rows
//! along its lines: the own row as is, a coarser row's containing cell, a finer row's
//! cells reduced in a fixed order (so the result does not depend on the ranks) as Red
//! says.  The column hand-overs of the RT (the sweeps' interface states, the column
//! reductions, the top and wall data, the beam and the VEF rays) all go through it.
//!
//! A coarse column and the fine sub-columns under (or over) it form a TREE.  What the
//! records are decides the reduction: a quantity per steradian or per volume (a flux G,
//! a conductance, a potential, a state) is the solid-angle weighted mean of the finer
//! cells (Red::mean), so the extensive flow it carries (w x, w the cell's solid angle) is
//! conserved across the interface, and a coarser row's value holds in every finer cell
//! under it; an extensive one (a power, a column sum) is the finer cells' sum, and a
//! coarser cell's value is shared out by solid angle (Red::ext); a verdict is the largest
//! (Red::max; TreeMax makes it the whole tree's).  Rows of equal factor copy (bitwise).

#include <vector>

#include "athena.hpp"

class Mesh;

namespace two_stream_rt {

enum class Red {mean, max, ext};   // a finer row's cells: see the file's notes

class ColumnMap {
 public:
  explicit ColumnMap(Mesh *pm);
  int nrow;                 // x1 MeshBlock rows of every column
  int rmax;                 // largest lateral factor ratio between two rows
  int root;                 // the coarsest row (the top one of equals): counts the tree
  int64_t ncol;             // the trees (the root row's columns) of the whole mesh
  std::vector<int> hrow;    // (m): the x1 row of this rank's MeshBlock m
  DvceArray1D<int> row;     // the same on the device
  DvceArray1D<int> rfac;    // (row): the row's lateral factor
  // rec (nmb, nv, nx3, nx2), active cells -> col (nmb, nrow, nv, nx3, nx2)
  void Gather(const DvceArray4D<Real> &rec, DvceArray5D<Real> &col,
              const Red red = Red::mean);
  // rec (nmb, nv, nx3, nx2) -> the largest of the whole tree, in every row
  void TreeMax(DvceArray4D<Real> &rec);
  // a column sweep across the rows as a pipeline, bitwise the one-block recurrence: dir
  // +1 from row 0 up, -1 from the top row down; round t runs launch(r, first) on the
  // MeshBlocks of row r only (first: the sweep's first row, which starts from its own
  // boundary value), each reads its incoming carry cin(m, v, k, j) and writes its
  // outgoing carry cout (nmb, nv, nx3, nx2); between rounds cout of row r becomes cin of
  // row r + dir (reduced as red says)
  template <class F>
  void Pipe(const int dir, DvceArray4D<Real> &cout, DvceArray4D<Real> &cin,
            const F &launch, const Red red = Red::mean) {
    for (int t = 0; t < nrow; ++t) {
      const int r = (dir > 0) ? t : nrow - 1 - t;
      launch(r, t == 0);
      if (t == nrow - 1) break;
      Gather(cout, pcol, red);
      if (cin.extent_int(1) != cout.extent_int(1)) {
        cin = DvceArray4D<Real>("tscm_cin", cout.extent_int(0), cout.extent_int(1),
                                cout.extent_int(2), cout.extent_int(3));
      }
      auto ci = cin; auto pc = pcol; auto rw = row;
      const int nq = nrow;
      par_for("tscm_carry", DevExeSpace(), 0, ci.extent_int(0) - 1, 0,
      ci.extent_int(1) - 1, 0, ci.extent_int(2) - 1, 0, ci.extent_int(3) - 1,
      KOKKOS_LAMBDA(const int m, const int v, const int k, const int j) {
        const int q = rw(m) - dir;
        if (q >= 0 && q < nq) ci(m, v, k, j) = pc(m, q, v, k, j);
      });
    }
  }

  // (public: nvcc's extended lambdas need an accessible enclosing function)
  void Exchange(const DvceArray4D<Real> &rec);   // rec's rows into stg
  void Weights();                                // wown, wst (from the constructor)

 private:
  Mesh *pmesh;
  int nx2, nx3;
  std::vector<int> peer, scnt, rcnt;   // peer ranks, elements sent / received
  DvceArray1D<int> sm, so;             // send: block, cell (k nx2 + j)
  DvceArray1D<int> rm, rq, ro;         // recv: block, row, staging cell
  DvceArray1D<int> rr;                 // (m, q): a finer row's ratio, 1 equal, 0 coarser
  DvceArray5D<Real> stg;               // (m, q, v, rmax nx3, rmax nx2)
  DvceArray5D<Real> pcol, tcol;        // Pipe's gathered carries; TreeMax's
  DvceArray4D<Real> wst;               // (m, q, rmax nx3, rmax nx2): staged solid angles
  DvceArray3D<Real> wown;              // (m, nx3, nx2): the own cells' solid angles
  DvceArray1D<Real> sbuf, rbuf;
};

}  // namespace two_stream_rt
#endif  // UTILS_TWO_STREAM_COLUMN_MAP_HPP_
