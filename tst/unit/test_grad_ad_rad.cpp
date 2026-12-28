//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file test_grad_ad_rad.cpp
//! \brief standalone unit test: pgen_eos::GradAdRad against the isentrope of an ideal gas
//! + radiation, integrated from T ds = du + P dv alone (no chi's, no c_p), at gas shares
//! of the pressure 1, .5, .12 and .02.  See tst/unit/README.

#include <cmath>
#include <cstdio>

#include "athena.hpp"
#include "parameter_input.hpp"
#include "coordinates/coordinates.hpp"
#include "mesh/mesh.hpp"
#include "eos/eos.hpp"
#include "pgen/pgen_eos_utils.hpp"

namespace {
// rho = T = p_gas = 1 at the point; e_rad = a T^4
struct Mix {double a, gm1;};
double Press(const Mix &m, const double d, const double t) {
  return d*t + m.a*t*t*t*t/3.0;
}
double Uspec(const Mix &m, const double d, const double t) {   // energy per mass
  return t/m.gm1 + m.a*t*t*t*t/d;
}
// dT/drho at constant entropy from du = P drho/rho^2, u's derivatives by differences
double Slope(const Mix &m, const double d, const double t) {
  const double h = 1.0e-5;
  const double ud = (Uspec(m, d*(1 + h), t) - Uspec(m, d*(1 - h), t))/(2*h*d);
  const double ut = (Uspec(m, d, t*(1 + h)) - Uspec(m, d, t*(1 - h)))/(2*h*t);
  return (Press(m, d, t)/(d*d) - ud)/ut;
}
double Isentrope(const Mix &m, const double lx) {   // T at rho = exp(lx), RK4 from (1, 1)
  const int n = 200;
  double t = 1.0;
  for (int i=0; i<n; ++i) {
    const double h = lx/n, x = i*h;
    auto f = [&](const double y, const double tt) {
      return Slope(m, exp(y), tt)*exp(y);
    };
    const double k1 = f(x, t), k2 = f(x + 0.5*h, t + 0.5*h*k1);
    const double k3 = f(x + 0.5*h, t + 0.5*h*k2), k4 = f(x + h, t + h*k3);
    t += h*(k1 + 2*k2 + 2*k3 + k4)/6.0;
  }
  return t;
}
}  // namespace

int main() {
  int nfail = 0;
  for (const double share : {1.0, 0.5, 0.12, 0.02}) {
    const double pr = 1.0/share - 1.0;
    const Mix m = {3.0*pr, 2.0/3.0};
    const double lx = 1.0e-2, tp = Isentrope(m, lx), tm = Isentrope(m, -lx);
    const double ref = log(tp/tm)/log(Press(m, exp(lx), tp)/Press(m, exp(-lx), tm));
    Real p, chr, cht, rtcv;
    const Real nad = pgen_eos::GradAdRad(1.0, 1.0, 1.0, 1.0, 1.0, 1.5, pr, p, chr, cht,
                                         rtcv);
    const double err = nad/ref - 1.0;
    const bool ok = fabs(err) < 1.0e-4;
    nfail += !ok;
    std::printf("%s gas share %.2f: nabla_ad %.8f, isentrope %.8f, difference %.1e\n",
                ok ? "PASS" : "FAIL", share, static_cast<double>(nad), ref, err);
  }
  return nfail;
}
