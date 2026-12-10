//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
// ray_face_sp.cpp: the rays' energy flux at spherical-polar faces, face_average = depth
// (RayFaceDepth, then AreaStream's area factor as in FaceWeights at w = 1).  A stream
// without sources keeps A H: across theta faces H = 1/sin(theta), so the face flux is
// 1/sin(theta_f); across phi faces H = 1.  Both signs; cells of depth 0, 1 and steps of
// 100; a wedge 45-135 deg and 0-180 deg, all faces off the poles.  PASS: <= 1e-13.
// split: the same for the rays' donor sum.  unequal: two faces with a step in A H
// against the formula worked out by hand (the half depths).  Build as ceiling_cell.cpp.
#include <cmath>
#include <cstdio>
#include "athena.hpp"
#include "mesh/mesh.hpp"
#include "rad_vet/rad_vet.hpp"
#include "rad_vet/matter/rad_vet_momentum.hpp"

using namespace radvet;   // NOLINT

int main(int argc, char *argv[]) {
  Kokkos::initialize(argc, argv);
  double worst[2] = {0.0, 0.0}, hand = 0.0;   // split, depth; unequal A H
  {
    const int n = 32;
    SolveArgs x{};
    x.sph = x.geo = true;
    x.c = 1.0;
    x.cs = DvceArray5D<Real>("cs", 1, CLN_JR + 1, 2, n, 1);
    x.op = DvceArray5D<Real>("op", 1, VET_OP_T + 1, 2, n, 1);
    x.tg = DvceArray3D<Real>("tg", 1, 4, n + 1);
    x.x1v = DvceArray2D<Real>("x1v", 1, 1);
    x.x1v(0,0) = 3.0;
    for (int d = 1; d < 3; ++d) {
      x.fc[d].s = DvceArray5D<Real>("s", 1, CLF_NS, 2, n, 1);
      x.fc[d].o = DvceArray5D<Real>("o", 1, 20, 2, n, 1);
    }
    for (int pole = 0; pole < 2; ++pole) for (int d = 1; d < 3; ++d)
    for (int sg = -1; sg < 2; sg += 2) for (int o = 0; o < 3; ++o) {
      const double t0 = pole ? 0.0 : 0.25*M_PI, dt = (pole ? 1.0 : 0.5)*M_PI/n;
      x.idx[1] = x.idx[2] = 1.0/dt;
      for (int j = 0; j <= n; ++j) {
        x.tg(0,3,j) = std::sin(t0 + j*dt);
        x.tg(0,2,j < n ? j : 0) = std::sin(t0 + (j < n ? j + 0.5 : 0.5)*dt);
      }
      for (int k = 0; k < 2; ++k) for (int j = 0; j < n; ++j) {
        const double h = (d == 1) ? 1.0/x.tg(0,2,j) : 1.0;
        x.cs(0,CLN_JR,k,j,0) = 2.0*h;
        x.cs(0,((sg > 0) ? CLN_HP : CLN_HM)+d,k,j,0) = 0.5*sg;
        x.cs(0,((sg > 0) ? CLN_HM : CLN_HP)+d,k,j,0) = 0.0;
        const double tc = (o == 0) ? 0.0 : ((o == 2 && (j + k)%2) ? 100.0 : 1.0);
        x.op(0,VET_OP_T,k,j,0) = tc/dt;
      }
      for (int j = 1; j < n; ++j) for (int rld = 0; rld < 2; ++rld) {
        const int k = (d == 2), jd = (d == 1 && sg > 0) ? j - 1 : j;
        const double hd = sg*((d == 1) ? 1.0/x.tg(0,2,jd) : 1.0);   // the donor's
        x.rld = rld;
        const double f = rld ? RayFaceDepth(x, d, 0, k, j, 0, hd) : hd;
        x.fc[d](0,CLF_HP,k,j,0) = (sg > 0) ? f : 0.0;
        x.fc[d](0,CLF_HM,k,j,0) = (sg > 0) ? 0.0 : f;
        Real pl = 0.0, pr = 0.0;
        AreaStream(x, d, 0, k, j, 0, 1.0, pl, pr);
        const double ex = sg*((d == 1) ? 1.0/x.tg(0,3,j) : 1.0);
        worst[rld] = std::fmax(worst[rld], std::fabs((f + pl + pr)/ex - 1.0));
      }
    }
    // H = 1 | 2 to the right, chi 2 | 4, r 3, half cell 0.05 rad: half depths
    // 0.3 | 0.6 (theta; sin 0.5 | 0.6, face 0.55), 0.18 | 0.36 (phi; sin 0.6)
    x.idx[1] = x.idx[2] = 10.0;
    x.rld = true;
    x.tg(0,2,0) = 0.5, x.tg(0,2,1) = 0.6, x.tg(0,3,1) = 0.55;
    const double ex[2] = {1.141118066654848, 1.190446505702888};
    for (int d = 1; d < 3; ++d) {
      for (int s = 0; s < 2; ++s) {
        const int k = (d == 2) ? s : 1, j = (d == 2) ? 1 : s;
        x.cs(0,CLN_JR,k,j,0) = 2.0*(1 + s);
        x.cs(0,CLN_HP+d,k,j,0) = 0.5;
        x.cs(0,CLN_HM+d,k,j,0) = 0.0;
        x.op(0,VET_OP_T,k,j,0) = 2.0*(1 + s);
      }
      const double f = RayFaceDepth(x, d, 0, 1, 1, 0, 1.0);
      hand = std::fmax(hand, std::fabs(f/ex[d-1] - 1.0));
    }
  }
  Kokkos::finalize();
  const bool bad = !(worst[0] <= 1e-13 && worst[1] <= 1e-13 && hand <= 1e-13);
  std::printf("ray_face_sp: worst error split %.1e depth %.1e unequal %.1e, %s\n",
              worst[0], worst[1], hand, bad ? "FAIL" : "PASS");
  return bad;
}
