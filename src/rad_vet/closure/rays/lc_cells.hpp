#ifndef RAD_VET_CLOSURE_RAYS_LC_CELLS_HPP_
#define RAD_VET_CLOSURE_RAYS_LC_CELLS_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file lc_cells.hpp
//! \brief the rays' cells: a slot (one of each orbit of cells under the mesh's symmetry)
//! and a lane (LcCells), the lanes' steps for each mesh (LcStep), a cell's neighbours,
//! and where a cell lies in the MeshBlocks (LcMap)
//!
//! Cells are global, t = c*n3 + lane (c the slot, without layers i*n2 + j), i from the
//! first shell held (LcData::i0).  A line's segment list serves the n3 lanes (the phi
//! rotation is a symmetry of the mesh): lane a of segment s lies in cell (sg(s).c, (a +
//! sg(s).dk) mod n3).

#include <type_traits>

#include "athena.hpp"

namespace radvet {

// The mesh maps onto itself by its lanes: phi steps (sp), the cube's 24 rotations (cs),
// shifts along x2 and x3 (Cartesian).  A line is held once, with its n images; a cell is
// a slot, one of each orbit of cells, and the lane that takes the slot's first cell to it
enum LcKind {LC_SP = 0, LC_CS = 1, LC_CART = 2};
// (added to it: the kernels of the shared values, LcData::wall)
constexpr int LC_WALL = 8;

// lane a of a crossing whose own shift is dk lies in lane To(a, dk); From is its inverse.
// kd = 0 (the shell-mean star's one lane): no shifts
template <int G> struct LcStep;

// f(kind) with the mesh's kind g as a type: the kernels are made once for each
template <class F>
void LcWithKind(const int g, const F &f) {
  if (g == LC_CART) {
    f(std::integral_constant<int, LC_CART>());
  } else if (g == LC_CS) {
    f(std::integral_constant<int, LC_CS>());
  } else {
    f(std::integral_constant<int, LC_SP>());
  }
}

template <> struct LcStep<LC_SP> {
  static constexpr bool rec = true;   // (the tallies' own records, LcRec)
  int n, kd;
  KOKKOS_FORCEINLINE_FUNCTION int To(const int a, const int dk) const {
    int k = a + (dk & kd);
    if (k >= n) {k -= n;}
    return k;
  }
  KOKKOS_FORCEINLINE_FUNCTION int From(const int k, const int dk) const {
    int a = k - (dk & kd);
    if (a < 0) {a += n;}
    return a;
  }
};

// shifts along x2 and x3 (Cartesian): lane a = a2 l3 + a3, dk = d2 << 12 | d3
KOKKOS_FORCEINLINE_FUNCTION int LcLaneShift(const int a, const int dk, const int l2,
                                            const int l3, const int s) {
  const int a2 = a/l3;
  int y = a2 + s*(dk >> 12), z = a - a2*l3 + s*(dk & 4095);
  if (y >= l2) {y -= l2;}
  if (z >= l3) {z -= l3;}
  if (y < 0) {y += l2;}
  if (z < 0) {z += l3;}
  return y*l3 + z;
}

template <> struct LcStep<LC_CART> {
  static constexpr bool rec = true;
  int l2, l3, kd;
  KOKKOS_FORCEINLINE_FUNCTION int To(const int a, const int dk) const {
    return LcLaneShift(a, dk & kd, l2, l3, 1);
  }
  KOKKOS_FORCEINLINE_FUNCTION int From(const int k, const int dk) const {
    return LcLaneShift(k, dk & kd, l2, l3, -1);
  }
};

template <> struct LcStep<LC_CS> {   // (products and quotients in the cube's group)
  static constexpr bool rec = false;
  const unsigned char *t;
  int kd;
  KOKKOS_FORCEINLINE_FUNCTION int To(const int a, const int dk) const {
    return t[24*a + (dk & kd)];
  }
  KOKKOS_FORCEINLINE_FUNCTION int From(const int k, const int dk) const {
    return t[576 + 24*k + (dk & kd)];
  }
};

// The cells held.  Without layers a slot is a shell's row j (sp).  In a shell of cells u
// times finer than the coarsest layer's (u = 1: no layers) lane a of a crossing lies u a
// cells on.  So the cells are counted slot by slot, a slot the n cells of one shell, one
// row j and one k mod u: t = slot*n + lane, and a crossing keeps its slot in every lane
struct LcShell {
  // first slot, first row (LcSlt::r), u, the shell's rows, phi cells
  int c0, r0, u, n2, n3;
  // its r-, r+ face on a coarser shell: first landing slot, or -1
  // the light out through high faces that no cell above keeps, as rows of LcData::bus:
  // its r+ face at the mesh's end or below a coarser shell (by slot), its last theta face
  // at a mirror or pole (by k mod u), its xi+ and eta+ faces at a panel's edge (cs: both
  // cells have such a row), its last x2 and x3 faces at an open end (Cartesian); or -1
  int ld[2];
  int hr, ht;
};

// a slot's shell, row j, k mod u, its areas', LcData::ro's row
struct LcSlt {int i, j, k, r, o;};

// a cell's place in its lanes' frame: the mesh's own j, k (sp); on the cubed sphere lane
// a = 4 p + q is a quarter q of panel p, j and k from the panel's middle to its edges
// (lc::CsLanes)
struct LcPos {int i, j, k, a;};

struct LcCells {
  int n;                      // lanes
  int g;                      // LcKind
  int w[2];                   // the theta ends (sp): 0 periodic, 1 mirror, 2 pole
  DvceArray1D<LcShell> sh;   // (one more: the ends)
  DvceArray1D<LcSlt> sl;
  DvceArray1D<unsigned char> gr;   // (cs: LcStep's)
  int ov[4];                       // (cs: lc::CsLanes::over)
  // Cartesian: a shell has u slots along x2 and u along x3 (one where x3 is one cell:
  // flat); l3 lanes along x3.  An open end: the lanes' ring has two cells of the coarsest
  // layer more there, black (the first beyond the high end, the second before the low
  // one); j, k count on
  int l3;
  bool flat = false, op[2] = {false, false};
  KOKKOS_INLINE_FUNCTION int U3(const int i) const {return flat ? 1 : sh(i).u;}
  // whether p is such a cell, not one of the mesh
  KOKKOS_INLINE_FUNCTION bool Off(const LcPos &p) const {
    return g == LC_CART && (p.j >= sh(p.i).n2 || p.k >= sh(p.i).n3);
  }
  KOKKOS_INLINE_FUNCTION int64_t Cell(const LcPos &p) const {
    const LcShell s = sh(p.i);
    if (g == LC_CS) {return static_cast<int64_t>(s.c0 + p.j*(s.n2/2) + p.k)*n + p.a;}
    if (g == LC_CART) {
      const int u = U3(p.i);
      return static_cast<int64_t>(s.c0 + (p.j % s.u)*u + p.k % u)*n +
             (p.j/s.u)*l3 + p.k/u;
    }
    if (s.u == 1) {return static_cast<int64_t>(s.c0 + p.j)*n + p.k;}
    return static_cast<int64_t>(s.c0 + p.j*s.u + p.k % s.u)*n + p.k/s.u;
  }
  KOKKOS_INLINE_FUNCTION LcPos Pos(const int64_t t) const {
    const LcSlt s = sl(t/n);
    const int a = static_cast<int>(t % n);
    if (g == LC_CS) {return {s.i, s.j, s.k, a};}
    if (g == LC_CART) {return {s.i, s.j + sh(s.i).u*(a/l3), s.k + U3(s.i)*(a % l3), 0};}
    return {s.i, s.j, s.k + sh(s.i).u*a, 0};
  }
  // whether the cell through face f lies in another quarter (cs): it touches p's face f
  // with its own face f ^ 6 then, not f ^ 1
  KOKKOS_INLINE_FUNCTION bool Over(const LcPos &p, const int f) const {
    return g == LC_CS && f > 1 &&
           ((f < 4) ? p.j : p.k) == ((f & 1) ? sh(p.i).n2/2 - 1 : 0);
  }
  // the face of the cell beyond p's face f with which it touches p (at a mirror p's own;
  // at a pole both cells' theta faces are the same end's)
  KOKKOS_INLINE_FUNCTION int Back(const LcPos &p, const int f) const {
    if (Over(p, f)) {return f ^ 6;}
    if (g == LC_SP && f < 4 && w[f & 1] != 0 && p.j == ((f & 1) ? sh(p.i).n2 - 1 : 0)) {
      return f;
    }
    return f ^ 1;
  }
  // the cell beside p, in its shell, through its face f (2 ..: theta-, theta+, phi-,
  // phi+)
  KOKKOS_INLINE_FUNCTION LcPos Next(const LcPos &p, const int f) const {
    const LcShell s = sh(p.i);
    int j = p.j, k = p.k;
    const int d = (f & 1) ? 1 : -1;
    if (g == LC_CS) {
      if (!Over(p, f)) {return {p.i, j + ((f < 4) ? d : 0), k + ((f < 4) ? 0 : d), p.a};}
      const int e = (f & 1) ? s.n2/2 - 1 : 0, a = gr(24*p.a + ov[f-2]);
      if (f < 4) {return {p.i, k, e, a};}
      return {p.i, e, j, a};
    }
    if (g == LC_CART) {
      const int m2 = s.n2 + (op[0] ? 2*s.u : 0), m3 = s.n3 + (op[1] ? 2*s.u : 0);
      return (f > 3) ? LcPos{p.i, j, (k + d + m3) % m3, 0}
                     : LcPos{p.i, (j + d + m2) % m2, k, 0};
    }
    if (f > 3) {return {p.i, j, (k + d + s.n3) % s.n3, 0};}
    j += d;
    if (j < 0 || j >= s.n2) {
      const int e = w[j < 0 ? 0 : 1];
      if (e == 0) {
        j = (j + s.n2) % s.n2;
      } else {
        j = (j < 0) ? 0 : s.n2 - 1;
        if (e == 2) {k = (k + s.n3/2) % s.n3;}
      }
    }
    return {p.i, j, k, 0};
  }
  // from and to the mesh's own j, k (all MeshBlocks', in the shell's layer)
  KOKKOS_INLINE_FUNCTION LcPos At(const int i, const int j, const int k) const {
    if (g == LC_CS) {   // (k: the panels one after the other)
      const int nf = sh(i).n2, h = nf/2, p = k/nf, x = j - h, y = k % nf - h;
      if (y >= 0) {
        return (x >= 0) ? LcPos{i, x, y, 4*p} : LcPos{i, y, -1 - x, 4*p + 1};
      }
      return (x < 0) ? LcPos{i, -1 - x, -1 - y, 4*p + 2} : LcPos{i, -1 - y, x, 4*p + 3};
    }
    return {i, j, k, 0};
  }
  KOKKOS_INLINE_FUNCTION int64_t Num(const int i, const int j, const int k) const {
    return Cell(At(i, j, k));
  }
  KOKKOS_INLINE_FUNCTION LcPos Mesh(const int64_t t) const {
    const LcPos o = Pos(t);
    if (g != LC_CS) {return o;}
    const int nf = sh(o.i).n2, h = nf/2, q = o.a % 4;
    const int x = (q == 0) ? o.j : ((q == 1) ? -1 - o.k : ((q == 2) ? -1 - o.j : o.k));
    const int y = (q == 0) ? o.k : ((q == 1) ? o.j : ((q == 2) ? -1 - o.k : -1 - o.j));
    return {o.i, x + h, (o.a/4)*nf + y + h, 0};
  }
  KOKKOS_INLINE_FUNCTION int Lane(const int a, const int dk) const {
    if (g == LC_CART) {return LcLaneShift(a, dk, n/l3, l3, 1);}
    return (g == LC_CS) ? gr(24*a + dk) : (a + dk) % n;
  }
  // face f of the mesh's cells as a face of lane a's, in the lane's frame, and back
  KOKKOS_INLINE_FUNCTION int Turn(const int f, const int q) const {
    if (g != LC_CS || f < 2) {return f;}
    // (3, 5, 2, 4)
    const int at = ((f < 4) ? 0 : 1) + ((f & 1) ? 0 : 2), z = (at + q) & 3;
    return ((z & 1) ? 4 : 2) + ((z < 2) ? 1 : 0);
  }
  KOKKOS_INLINE_FUNCTION int OfMesh(const int f, const int a) const {
    return Turn(f, 4 - a % 4);
  }
  KOKKOS_INLINE_FUNCTION int ToMesh(const int f, const int a) const {
    return Turn(f, a % 4);
  }
};

// a face's momentum from the frame of the cell beside it to that of the one whose face f
// it is, where a quarter turn lies between them (LcCells::Over)
KOKKOS_INLINE_FUNCTION
void LcOver(const int f, Real *h) {
  const Real a = h[1];
  h[1] = (f < 4) ? -h[2] : h[2];
  h[2] = (f < 4) ? a : -a;
}

// where a cell's tallies are: MeshBlock by MeshBlock (a rank's are one run), in one the
// slots one after the other
struct LcMap {
  int nx1, nx2, nx3, i0, g0, g1;   // (own MeshBlocks: g0 .. g1 - 1)
  DvceArray2D<int> dv;         // (i + i0)/nx1, j/nx2, k/nx3: the quotients, looked up
  DvceArray1D<int> gid;        // of a place in the lattice of MeshBlocks, x1 row by row
  DvceArray2D<int> row;        // an x1 row's first place, its MeshBlocks along x2
  DvceArray2D<int> org;        // a MeshBlock's first cell held (i, j, k), its shells held
  DvceArray1D<int64_t> base;   // cells held before it
  KOKKOS_INLINE_FUNCTION int Gid(const int i, const int j, const int k) const {
    const int r = dv(0,i);
    return gid(row(r,0) + dv(2,k)*row(r,1) + dv(1,j));
  }
  KOKKOS_INLINE_FUNCTION int64_t Num(const int g) const {   // (slot v is v Num further)
    return static_cast<int64_t>(org(g,3))*nx2*nx3;
  }
  KOKKOS_INLINE_FUNCTION
  int64_t At(const int nv, const int g, const int i, const int j, const int k) const {
    return nv*base(g) +
           (static_cast<int64_t>(i - org(g,0))*nx2 + j - org(g,1))*nx3 + k - org(g,2);
  }
};

}  // namespace radvet
#endif  // RAD_VET_CLOSURE_RAYS_LC_CELLS_HPP_
