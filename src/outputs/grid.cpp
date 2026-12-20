//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file grid.cpp
//! \brief file_type = grid: the grid points of every MeshBlock (the AthenaK counterpart
//! of the x1f/x1v/x2f/x2v/x3f/x3v, LogicalLocations and Levels datasets of an Athena++
//! .athdf file, in a file of their own), written once at the start of a run, after a
//! restart unless the block's previous file holds the same grid (a chain on a fixed mesh
//! keeps the file of its first link), and after every adaptive mesh refinement that
//! changes the mesh.  The
//! same code on every geometry (Cartesian, stretched Cartesian, spherical polar, cubed
//! sphere); all positions in double precision.
//!
//!   <output5>
//!   file_type = grid     # no dt / dcycle / variable needed (dt, if given, is ignored)
//!   id        = grid     # optional: the file id (default grid)
//!   cartesian = true     # optional: the (x, y, z) of every cell centre (default: true
//!                        #   on spherical polar and cubed sphere, false on Cartesian
//!                        #   meshes, where they are x1v, x2v, x3v)
//!   ghost_zones = false  # optional: (x, y, z) also of the ghost cells (default false;
//!                        #   the 1-D face / centre arrays always carry the ghosts)
//!
//! File bin/<basename>.<id>.<NNNNN>.grid (NNNNN = the block's file_number, kept in the
//! restart file like every output's).  Layout:
//!  1. ASCII header, "key=value" lines, the first "Athena grid output version=1", the
//!     last "end of header"; keys: geometry (cartesian / spherical_polar / cubed_sphere),
//!     stretched (0/1), time, cycle, first cycle (the first cycle whose snapshots have
//!     this mesh: cycle at the start of a run, cycle + 1 after a restart or a
//!     refinement, whose snapshot of this cycle was written before), root level, number of meshblocks, nx1 nx2 nx3 ng
//!     (cells of one MeshBlock), ncells1..3 (incl. ghosts), is ie js je ks ke (active
//!     cells in those arrays), cartesian (0/1), xyz range (i0 i1 j0 j1 k0 k1, inclusive),
//!     record size (bytes of one MeshBlock record), the mesh extents x1min..x3max
//!  2. one record per MeshBlock, in gid order, all little-endian native:
//!       int32 [8]   gid, lx1, lx2, lx3, level (physical: logical - root level), panel
//!                   (cubed sphere 0..5, else -1), 0, 0
//!       float64 [6] x1min x1max x2min x2max x3min x3max (the block's extents, as in a
//!                   binary output: the LOGICAL ones on a stretched grid)
//!       float64     x1f[ncells1+1] x1v[ncells1] x2f[ncells2+1] x2v[ncells2]
//!                   x3f[ncells3+1] x3v[ncells3]   (Coordinates' own values, ghosts incl.)
//!       cartesian = 1 only: float64 x[nk][nj][ni], y[..], z[..] over the xyz range,
//!                   the Cartesian position of the centre (x1v, x2v, x3v):
//!                   spherical polar  (r sin th cos ph, r sin th sin ph, r cos th)
//!                   cubed sphere     r * cubed_sphere::PanelToCart(panel, xi, eta)
//! Reader: vis/python/athena_read.py grid() (and gridfile_for()).

#include <sys/stat.h>  // mkdir

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "athena.hpp"
#if MPI_PARALLEL_ENABLED
#include <mpi.h>
#endif
#include "globals.hpp"
#include "parameter_input.hpp"
#include "coordinates/coordinates.hpp"
#include "coordinates/cubed_sphere.hpp"
#include "mesh/mesh.hpp"
#include "outputs.hpp"
#include "outputs/grid_points.hpp"

//----------------------------------------------------------------------------------------
// GridOutput constructor

GridOutput::GridOutput(ParameterInput *pin, Mesh *pm, OutputParameters op) :
    BaseTypeOutput(pin, pm, op) {
  const bool curvi = pm->use_spherical_polar || pm->use_cubed_sphere;
  cart_ = pin->GetOrAddBoolean(op.block_name, "cartesian", curvi);
  mkdir("bin", 0775);
}

//----------------------------------------------------------------------------------------
//! \fn std::vector<int> GridOutput::Signature
//! \brief the mesh as it is now: the MeshBlocks' logical locations in gid order (equal
//! signatures = the same grid file; a load balance that only moves blocks between ranks
//! writes none)

std::vector<int> GridOutput::Signature(Mesh *pm) const {
  std::vector<int> s;
  s.reserve(5*pm->nmb_total + 1);
  s.push_back(pm->nmb_total);
  for (int g = 0; g < pm->nmb_total; ++g) {
    const LogicalLocation &l = pm->lloc_eachmb[g];
    s.insert(s.end(), {l.lx1, l.lx2, l.lx3, l.level, l.panel});
  }
  return s;
}

//----------------------------------------------------------------------------------------
//! \fn void GridOutput::WriteIfMeshChanged
//! \brief after an adaptive refinement: a new file only if the mesh changed

void GridOutput::WriteIfMeshChanged(Mesh *pm, ParameterInput *pin) {
  if (Signature(pm) != sig_) {Write(pm, pin, true);}
}

//----------------------------------------------------------------------------------------
//! \fn std::string GridOutput::GeomHeader
//! \brief the header lines after the time lines: everything the grid points depend on
//! but the MeshBlocks' locations (a restart compares them with its previous file's)

std::string GridOutput::GeomHeader(Mesh *pm, std::size_t rec) const {
  const auto &ic = pm->mb_indcs;
  const int n1 = ic.nx1 + 2*ic.ng, n2 = (ic.nx2 > 1) ? ic.nx2 + 2*ic.ng : 1,
            n3 = (ic.nx3 > 1) ? ic.nx3 + 2*ic.ng : 1;
  int r[6];
  XyzRange(pm, r);
  const bool cs = pm->use_cubed_sphere, sp = pm->use_spherical_polar;
  const bool stretched = pm->use_grid_stretch_r || pm->use_grid_stretch_r_poly ||
                         pm->use_grid_stretch_theta || pm->cart_str1 || pm->layered;
  std::stringstream h;
  h.precision(17);
  h << "  geometry=" << (cs ? "cubed_sphere" : (sp ? "spherical_polar" : "cartesian"))
    << "\n  stretched=" << (stretched ? 1 : 0)
    << "\n  root level=" << pm->root_level
    << "\n  number of meshblocks=" << pm->nmb_total
    << "\n  nx1=" << ic.nx1 << "\n  nx2=" << ic.nx2 << "\n  nx3=" << ic.nx3
    << "\n  ng=" << ic.ng
    << "\n  ncells1=" << n1 << "\n  ncells2=" << n2 << "\n  ncells3=" << n3
    << "\n  is=" << ic.is << "\n  ie=" << ic.ie << "\n  js=" << ic.js
    << "\n  je=" << ic.je << "\n  ks=" << ic.ks << "\n  ke=" << ic.ke
    << "\n  cartesian=" << (cart_ ? 1 : 0)
    << "\n  xyz range=" << r[0] << " " << r[1] << " " << r[2] << " " << r[3] << " "
    << r[4] << " " << r[5]
    << "\n  record size=" << rec
    << "\n  x1min=" << pm->mesh_size.x1min << "\n  x1max=" << pm->mesh_size.x1max
    << "\n  x2min=" << pm->mesh_size.x2min << "\n  x2max=" << pm->mesh_size.x2max
    << "\n  x3min=" << pm->mesh_size.x3min << "\n  x3max=" << pm->mesh_size.x3max
    << "\nend of header\n";
  return h.str();
}

//----------------------------------------------------------------------------------------
//! \fn void GridOutput::XyzRange
//! \brief i0 i1 j0 j1 k0 k1 of the (x, y, z): the active cells, all with ghost_zones

void GridOutput::XyzRange(Mesh *pm, int r[6]) const {
  const auto &ic = pm->mb_indcs;
  const bool gz = out_params.include_gzs;
  r[0] = gz ? 0 : ic.is;  r[1] = gz ? ic.nx1 + 2*ic.ng - 1 : ic.ie;
  r[2] = gz ? 0 : ic.js;  r[3] = gz ? ((ic.nx2 > 1) ? ic.nx2 + 2*ic.ng - 1 : 0) : ic.je;
  r[4] = gz ? 0 : ic.ks;  r[5] = gz ? ((ic.nx3 > 1) ? ic.nx3 + 2*ic.ng - 1 : 0) : ic.ke;
}

//----------------------------------------------------------------------------------------
//! \fn std::size_t GridOutput::RecordSize

std::size_t GridOutput::RecordSize(Mesh *pm) const {
  const auto &ic = pm->mb_indcs;
  const int n1 = ic.nx1 + 2*ic.ng, n2 = (ic.nx2 > 1) ? ic.nx2 + 2*ic.ng : 1,
            n3 = (ic.nx3 > 1) ? ic.nx3 + 2*ic.ng : 1;
  int r[6];
  XyzRange(pm, r);
  const std::size_t nxyz = cart_ ?
      static_cast<std::size_t>(r[1] - r[0] + 1)*(r[3] - r[2] + 1)*(r[5] - r[4] + 1) : 0;
  const std::size_t nd1 = (2*n1 + 1) + (2*n2 + 1) + (2*n3 + 1);
  return 8*sizeof(int32_t) + (6 + nd1 + 3*nxyz)*sizeof(double);
}

//----------------------------------------------------------------------------------------
//! \fn void GridOutput::WriteAfterRestart
//! \brief a restart: a new file unless the previous file of this block (file_number - 1)
//! holds this very grid (the same header past the time lines, the same MeshBlocks), as
//! in every link of a chain on a fixed mesh: that file stays the one in force

void GridOutput::WriteAfterRestart(Mesh *pm, ParameterInput *pin) {
  int same = 0;
  if (global_variable::my_rank == 0 && out_params.file_number > 0) {
    char number[7];
    std::snprintf(number, sizeof(number), "%05d", out_params.file_number - 1);
    const std::string pf = "bin/" + out_params.file_basename + "." + out_params.file_id
                         + "." + number + ".grid";
    FILE *fp = std::fopen(pf.c_str(), "rb");
    if (fp != nullptr) {
      const std::size_t rec = RecordSize(pm);
      // the old header past its time lines
      std::string old, line;
      char c[4096];
      int nl = 0;
      while (std::fgets(c, sizeof(c), fp) != nullptr) {
        line = c;
        if (++nl > 4) old += line;
        if (line == "end of header\n") break;
      }
      const long hsz = std::ftell(fp);
      same = (old == GeomHeader(pm, rec)) ? 1 : 0;
      for (int g = 0; same == 1 && g < pm->nmb_total; ++g) {
        int32_t iv[8];
        if (std::fseek(fp, hsz + static_cast<long>(rec*g), SEEK_SET) != 0 ||
            std::fread(iv, sizeof(int32_t), 8, fp) != 8) {same = 0; break;}
        const LogicalLocation &l = pm->lloc_eachmb[g];
        const int32_t want[6] = {g, l.lx1, l.lx2, l.lx3, l.level - pm->root_level,
                                 pm->use_cubed_sphere ? l.panel : -1};
        for (int q = 0; q < 6; ++q) {if (iv[q] != want[q]) same = 0;}
      }
      std::fclose(fp);
      if (same == 1) {
        std::cout << "grid output: the grid of " << pf << " (unchanged): no new file"
                  << std::endl;
      }
    }
  }
#if MPI_PARALLEL_ENABLED
  MPI_Bcast(&same, 1, MPI_INT, 0, MPI_COMM_WORLD);
#endif
  if (same == 1) {
    sig_ = Signature(pm);
  } else {
    Write(pm, pin, true);
  }
}

//----------------------------------------------------------------------------------------
//! \fn void GridOutput::Write

void GridOutput::Write(Mesh *pm, ParameterInput *pin, bool next_cycle) {
  MeshBlockPack *pp = pm->pmb_pack;
  const GridPoints gp(pp);
  const bool cs = pm->use_cubed_sphere, sp = pm->use_spherical_polar;
  int xr[6];
  XyzRange(pm, xr);
  const int i0 = xr[0], i1 = xr[1], j0 = xr[2], j1 = xr[3], k0 = xr[4], k1 = xr[5];
  const std::size_t nxyz = cart_ ?
      static_cast<std::size_t>(i1 - i0 + 1)*(j1 - j0 + 1)*(k1 - k0 + 1) : 0;
  const std::size_t rec = RecordSize(pm);

  char number[7];
  std::snprintf(number, sizeof(number), "%05d", out_params.file_number);
  const std::string fname = "bin/" + out_params.file_basename + "." + out_params.file_id
                          + "." + number + ".grid";
  // the header: the time lines, then the grid's own (GeomHeader)
  std::stringstream h;
  h.precision(17);
  h << "Athena grid output version=1\n"
    << "  time=" << pm->time
    << "\n  cycle=" << pm->ncycle
    << "\n  first cycle=" << pm->ncycle + (next_cycle ? 1 : 0) << "\n"
    << GeomHeader(pm, rec);
  const std::string hs = h.str();

  // this rank's records
  const int nmb = pm->nmb_eachrank[global_variable::my_rank];
  const int gs = pm->gids_eachrank[global_variable::my_rank];
  std::vector<char> buf(rec*nmb);
  auto hsz = pp->pmb->mb_size.h_view;
  for (int m = 0; m < nmb; ++m) {
    char *p = buf.data() + rec*m;
    const LogicalLocation &l = pm->lloc_eachmb[gs + m];
    const int32_t iv[8] = {gs + m, l.lx1, l.lx2, l.lx3, l.level - pm->root_level,
                           cs ? l.panel : -1, 0, 0};
    std::memcpy(p, iv, sizeof(iv));
    p += sizeof(iv);
    auto put = [&p](const double x) {std::memcpy(p, &x, sizeof(x)); p += sizeof(x);};
    const RegionSize &s = hsz(m);
    for (Real x : {s.x1min, s.x1max, s.x2min, s.x2max, s.x3min, s.x3max}) put(x);
    for (int d = 0; d < 3; ++d) {
      const int nc = gp.Ncells(d);
      for (int i = 0; i <= nc; ++i) put(gp.Face(d, m, i));
      for (int i = 0; i < nc; ++i) put(gp.Center(d, m, i));
    }
    if (cart_) {
      // x, y, z planes, each (k, j, i) with i fastest
      char *px = p, *py = p + nxyz*sizeof(double), *pz = p + 2*nxyz*sizeof(double);
      for (int k = k0; k <= k1; ++k) {
        for (int j = j0; j <= j1; ++j) {
          for (int i = i0; i <= i1; ++i) {
            const Real r = gp.Center(0, m, i), a = gp.Center(1, m, j),
                       b = gp.Center(2, m, k);
            double q[3];
            if (cs) {
              Real u[3];
              cubed_sphere::PanelToCart(l.panel, a, b, u);
              for (int c = 0; c < 3; ++c) q[c] = r*u[c];
            } else if (sp) {
              q[0] = r*std::sin(a)*std::cos(b);
              q[1] = r*std::sin(a)*std::sin(b);
              q[2] = r*std::cos(a);
            } else {
              q[0] = r; q[1] = a; q[2] = b;
            }
            std::memcpy(px, &q[0], sizeof(double)); px += sizeof(double);
            std::memcpy(py, &q[1], sizeof(double)); py += sizeof(double);
            std::memcpy(pz, &q[2], sizeof(double)); pz += sizeof(double);
          }
        }
      }
    }
  }

  IOWrapper f;
  f.Open(fname.c_str(), IOWrapper::FileMode::write);
  if (global_variable::my_rank == 0) {f.Write_any_type(hs.c_str(), hs.size(), "byte");}
  // one MeshBlock at a time (no 2 GB limit of one MPI-IO call), collectively while
  // every rank has one left
  int nmin = nmb, nmax = nmb;
  for (int r = 0; r < global_variable::nranks; ++r) {
    nmin = std::min(nmin, pm->nmb_eachrank[r]);
    nmax = std::max(nmax, pm->nmb_eachrank[r]);
  }
  for (int m = 0; m < nmax; ++m) {
    const IOWrapperSizeT at = hs.size() + rec*static_cast<IOWrapperSizeT>(gs + m);
    std::size_t w = rec;
    if (m < nmin) {
      w = f.Write_any_type_at_all(buf.data() + rec*m, rec, at, "byte");
    } else if (m < nmb) {
      w = f.Write_any_type_at(buf.data() + rec*m, rec, at, "byte");
    }
    if (w != rec) {
      std::cout << "### FATAL ERROR in " << __FILE__ << " at line " << __LINE__
                << std::endl << "grid output: " << fname << " not written correctly"
                << std::endl;
      std::exit(EXIT_FAILURE);
    }
  }
  f.Close();

  // the mesh this file holds, and the counters (kept in the restart file)
  sig_ = Signature(pm);
  out_params.file_number++;
  pin->SetInteger(out_params.block_name, "file_number", out_params.file_number);
  if (global_variable::my_rank == 0) {
    std::cout << "grid output: " << fname << " (" << pm->nmb_total << " MeshBlocks, "
              << hs.size() + rec*pm->nmb_total << " bytes)" << std::endl;
  }
}
