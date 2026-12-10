//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
// mhd_cs_cell.cpp: cell-level unit test of the <mhd> conventions on the cubed sphere.
// A known Cartesian B, V and eint go through the real code expressions: the faces hold
// B.nhat (nhat_xi = (e_xi - c e_eta)/s), the cell field is the orthonormal triple
// (B.rhat, (b_xi + c b_eta)/s, b_eta), the momentum is covariant (rho V.e_a), and
// GnomonicRaiseVelMHDFloors inverts (ideal and general paths, with and without the
// velocity ceiling).  Checked: cos_cell = e_xi.e_eta; the triple = (B.rhat, B.e_xi,
// B.f2) and |triple|^2 = |B|^2; eint back to round-off; V back; the ceiling takes only
// KE (eint and |B|^2/2 unchanged); the x2 sweep's normal s by - c bz = B.nhat_xi and
// c by + s bz = B.e_eta (mhd_newdt); the face-normal metric |B|^2 of the Alfven floor;
// CsKeMom = rho |V|^2/2 (the star's ghosts).
// Build as ceiling_cell.cpp (header-only, against a configured CPU build B).
#include <cmath>
#include <cstdio>
#include "athena.hpp"
#include "parameter_input.hpp"
#include "mesh/mesh.hpp"
#include "eos/eos.hpp"
#include "coordinates/cubed_sphere.hpp"
#include "coordinates/gnomonic_raisevel_mhd.hpp"
#include "utils/eint_from_cons.hpp"

static double worst[12];
static const char *wname[12] = {"cos_cell", "bcc triple", "|bcc|^2-|B|^2", "eint back",
  "V back", "ceil eint", "ceil |V'|-vc", "ceil dE-dKE", "x2 normal/tangent",
  "va-floor |B|^2", "CsKeMom", "unit tangents"};
static void rec(int k, double v) {
  v = std::fabs(v);
  if (v > worst[k]) worst[k] = v;
}
static double dot(const double *a, const double *b) {
  return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

int main() {
  EOS_Data eos{};
  eos.gamma = 5.0/3.0;
  eos.is_ideal = true;
  eos.eos_type = EOSType::general;
  eos.dfloor = 1e-30; eos.pfloor = 1e-30; eos.tfloor = 1e-30; eos.sfloor = 0.0;
  eos.defer_cons_floors = true;
  const double pts[][2] = {{0.0, 0.0}, {0.3, -0.2}, {0.7, 0.7}, {-0.78, 0.6},
                           {0.78, -0.78}, {-0.5, -0.1}};
  const double bs[][3] = {{0.3, 0.0, 0.0}, {0.0, 0.4, 0.0}, {0.1, -0.2, 0.35},
                          {-0.37, 0.61, 0.70}};
  const double vs[][3] = {{0.0, 0.0, 0.0}, {0.2, -0.1, 0.05}, {-0.03, 0.4, -0.3}};
  int n = 0;
  for (int p = 0; p < 6; ++p) for (auto &pt : pts) for (auto &bb : bs) for (auto &vv : vs) {
    const double xi = pt[0], eta = pt[1];
    double q[3], e1[3], e2[3];
    cubed_sphere::PanelToCart(p, xi, eta, q);
    cubed_sphere::PanelTangents(p, xi, eta, e1, e2);
    rec(11, std::sqrt(dot(e1, e1)) - 1.0);
    rec(11, std::sqrt(dot(e2, e2)) - 1.0);
    const double x = std::tan(xi), y = std::tan(eta);
    const double c = -x*y/(std::sqrt(1 + x*x)*std::sqrt(1 + y*y));   // cos_cell
    const double s = std::sqrt(1.0 - c*c);                           // sin_cell
    rec(0, c - dot(e1, e2));
    double n1[3], n2[3], f2[3];
    for (int a = 0; a < 3; ++a) {
      n1[a] = (e1[a] - c*e2[a])/s;   // nhat_xi
      n2[a] = (e2[a] - c*e1[a])/s;   // nhat_eta = f2
      f2[a] = n2[a];
    }
    // the faces: B.nhat (uniform B: the face means are the centre values)
    const double b1 = dot(bb, q), bn2 = dot(bb, n1), bn3 = dot(bb, n2);
    // the code's cell triple (GnomonicEquiangleRaiseVelMHD, StarEmagCell, EmagBuild)
    const double bx = b1, by = (bn2 + c*bn3)/s, bz = bn3;
    rec(1, std::fabs(bx - dot(bb, q)) + std::fabs(by - dot(bb, e1)) +
           std::fabs(bz - dot(bb, f2)));
    const double b2 = dot(bb, bb);
    rec(2, (bx*bx + by*by + bz*bz) - b2);
    // mhd_newdt x2: B.nhat_xi and B.e_eta from the triple
    rec(8, std::fabs((s*by - c*bz) - bn2) + std::fabs((c*by + s*bz) - dot(bb, e2)));
    // the Alfven floor from the face-normal means (general_mhd / ideal_mhd)
    rec(9, (bx*bx + (bn2*bn2 + 2.0*c*bn2*bn3 + bn3*bn3)/(1.0 - c*c)) - b2);
    const double d = 1.3, eint = 0.9;
    const double V2 = dot(vv, vv);
    double m1 = d*dot(vv, q), m2 = d*dot(vv, e1), m3 = d*dot(vv, e2);
    rec(10, CsKeMom(m1, m2, m3, c)/d - 0.5*d*V2);
    for (int gen = 0; gen < 2; ++gen) for (int ce = 0; ce < 2; ++ce) {
      const double vc = ce ? 0.5*std::sqrt(V2) : 0.0;
      if (ce && !(V2 > 0.0)) continue;
      Real mm1 = m1, mm2 = m2, mm3 = m3;
      const double e0 = eint + 0.5*d*V2 + 0.5*b2;
      Real et = e0, v1, v2, v3, ei, pn, gn, tp;
      bool cu, fl;
      GnomonicRaiseVelMHDFloors(c, eos, gen == 1, vc, true, 1.0, d, bx, by, bz, mm1, mm2,
                                mm3, et, v1, v2, v3, ei, pn, gn, tp, cu, fl);
      double V[3];
      for (int a = 0; a < 3; ++a) V[a] = v1*q[a] + v2*e1[a] + v3*e2[a];
      const double Vn2 = dot(V, V);
      if (!ce) {
        rec(3, (ei - eint)/eint);
        rec(4, std::fabs(V[0] - vv[0]) + std::fabs(V[1] - vv[1]) + std::fabs(V[2] -
               vv[2]));
      } else {
        rec(5, (ei - eint)/eint);
        rec(6, std::sqrt(Vn2) - vc);
        rec(7, (e0 - et) - 0.5*d*(V2 - Vn2));
      }
      ++n;
    }
  }
  const double tol[12] = {1e-15, 1e-15, 1e-15, 1e-14, 1e-15, 1e-14, 1e-15, 1e-15, 1e-15,
                          1e-15, 1e-15, 1e-15};
  int bad = 0;
  for (int k = 0; k < 12; ++k) {
    const bool ok = worst[k] <= tol[k];
    bad += !ok;
    std::printf("%-20s %.3e  %s\n", wname[k], worst[k], ok ? "ok" : "FAIL");
  }
  std::printf("mhd_cs_cell: %d inversions, %s\n", n, bad ? "FAIL" : "PASS");
  return bad ? 1 : 0;
}
