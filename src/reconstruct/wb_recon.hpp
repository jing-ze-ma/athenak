#ifndef RECONSTRUCT_WB_RECON_HPP_
#define RECONSTRUCT_WB_RECON_HPP_
//========================================================================================
// AthenaXXX astrophysical plasma code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file wb_recon.hpp
//! \brief The well-balanced reconstruction helpers (static, device-inline) shared by
//! Hydro and MHD: both classes derive from WbRecon, so `Hydro::getWBq0` etc. still name
//! them. MHD's GridPiecewiseLinearX1 reconstructs B through the same routine (hyd false:
//! no background); a hydro caller passes hyd true.

#include "athena.hpp"
#include "eos/eos.hpp"
#include "reconstruct/plm.hpp"
#include "reconstruct/wb_plm_blend.hpp"
#include "utils/wb_background.hpp"

struct WbRecon {
      //---------------------------------------------------------------------------------
      //! \fn AddWbPrimFace
      //! \brief Adds background face-centered variables onto ql(i+1) and qr(i).

      KOKKOS_INLINE_FUNCTION
      static void AddWbPrimFace(const Real &qlwb_ip1, const Real &qrwb_i,
               Real &ql_ip1, Real &qr_i) {
        ql_ip1 += qlwb_ip1;
        qr_i   += qrwb_i;
        return;
      }

      //---------------------------------------------------------------------------------
      //! \fn AddWbPrimFaceX1
      //! \brief Adds background states onto face-centered primitive variables in
      //! x1-direction. This function should be called over [is-1,ie+1] to get BOTH L/R
      //! states over [is,ie]

      KOKKOS_INLINE_FUNCTION
      static void AddWbPrimFaceX1(TeamMember_t const &member, const int m,
                                  const int k, const int j,
           const int il, const int iu, const DvceArray5D<Real> &q,
           ScrArray2D<Real> &ql, ScrArray2D<Real> &qr) {
        int nvar = q.extent_int(1);
        for (int n=0; n<nvar; ++n) {
          par_for_inner(member, il, iu, [&](const int i) {
            AddWbPrimFace(q(m,n,k,j,i+1), q(m,n,k,j,i), ql(n,i+1), qr(n,i));
          });
        }
        return;
      }

      //---------------------------------------------------------------------------------
      //! \fn AddWbPrimFaceX2
      //! \brief Adds background states onto face-centered primitive variables in
      //! x2-direction. This function should be called over [js-1,je+1] to get BOTH L/R
      //! states over [js,je]

      KOKKOS_INLINE_FUNCTION
      static void AddWbPrimFaceX2(TeamMember_t const &member, const int m,
                                  const int k, const int j,
           const int il, const int iu, const DvceArray5D<Real> &q,
           ScrArray2D<Real> &ql_jp1, ScrArray2D<Real> &qr_j) {
        int nvar = q.extent_int(1);
        for (int n=0; n<nvar; ++n) {
          par_for_inner(member, il, iu, [&](const int i) {
            AddWbPrimFace(q(m,n,k,j+1,i), q(m,n,k,j,i), ql_jp1(n,i), qr_j(n,i));
          });
        }
        return;
      }

      //---------------------------------------------------------------------------------
      //! \fn AddWbPrimFaceX3
      //! \brief Adds background states onto face-centered primitive variables in
      //! x3-direction. This function should be called over [ks-1,ke+1] to get BOTH L/R
      //! states over [ks,ke]

      KOKKOS_INLINE_FUNCTION
      static void AddWbPrimFaceX3(TeamMember_t const &member, const int m,
                                  const int k, const int j,
           const int il, const int iu, const DvceArray5D<Real> &q,
           ScrArray2D<Real> &ql_kp1, ScrArray2D<Real> &qr_k) {
        int nvar = q.extent_int(1);
        for (int n=0; n<nvar; ++n) {
          par_for_inner(member, il, iu, [&](const int i) {
            AddWbPrimFace(q(m,n,k+1,j,i), q(m,n,k,j,i), ql_kp1(n,i), qr_k(n,i));
          });
        }
        return;
      }

      //---------------------------------------------------------------------------------
      //! \fn WbGasExtremum
      //! \brief a local extremum along x1 (slopes sL, sR) that drops the well-balanced
      //! faces.  eos.wb_ext_ref: not where the background q0 turns round the same way.
      //! That is balance (the effective gravity changes sign), and the gravity source
      //! keeps the background.  eos.wb_ext_keep: nowhere.  The source keeps the background
      //! in every cell, so a cell that drops it feels a jump of the order rho g dx when its
      //! slopes change sign.  A shock needs no fallback: the limiter flattens the
      //! deviation, and the face passes the cell's value by the background's half cell
      //! alone, the weight of the gas in it, as in cells without an extremum

      KOKKOS_INLINE_FUNCTION
      static bool WbGasExtremum(const EOS_Data &eos, const Real sL, const Real sR,
                                const Real q0_im1, const Real q0_i, const Real q0_ip1) {
        return sL*sR <= 0.0 && !eos.wb_ext_keep &&
               !(eos.wb_ext_ref && (q0_i - q0_im1)*sL > 0.0 &&
                 (q0_i - q0_im1)*(q0_ip1 - q0_i) < 0.0);
      }

      KOKKOS_INLINE_FUNCTION
      static void WbLocalPiecewiseLinearX1(TeamMember_t const &member,
           const EOS_Data &eos, const WBOption wb_option, const bool use_wb_rho,
           const int m, const int k, const int j,
           const int il, const int iu, const DvceArray5D<Real> &q,
           const DvceArray4D<Real> &phicc, const DvceArray4D<Real> &phi,
         const DvceArray5D<Real> &wbq0,
           ScrArray2D<Real> &ql, ScrArray2D<Real> &qr) {
        const auto wb_option_ = wb_option;

        Real igm1 = 1.0/(eos.gamma-1.0);
        int nvar = q.extent_int(1);
        for (int n=0; n<nvar; ++n) {
          if (n == (IEN) || (n == (IDN) && use_wb_rho)) {
            par_for_inner(member, il, iu, [&](const int i) {
              Real q0_im1, q0_ip1, q0_imh, q0_iph, q0_i;
              WBReadCache(wbq0, (n == (IEN)) ? WBVar::wb_eint : WBVar::wb_dens,
                     m, k, j, i,
                     q0_im1, q0_imh, q0_i, q0_iph, q0_ip1);

              Real q1_im1, q1_i, q1_ip1;
              WBFaceDev(wbq0, eos.wb_face_dev,
                        (n == (IEN)) ? WBVar::wb_eint : WBVar::wb_dens, m, k, j, i,
                        q(m,n,k,j,i-1), q(m,n,k,j,i), q(m,n,k,j,i+1),
                        q0_im1, q0_imh, q0_i, q0_iph, q0_ip1, q1_im1, q1_i, q1_ip1);

              PLM(q1_im1, q1_i, q1_ip1, ql(n,i+1), qr(n,i));

              ql(n,i+1) += q0_iph;
              qr(n,i) += q0_imh;

                // Left/right slopes (properly scaled)
                Real sL = q(m,n,k,j,i)   - q(m,n,k,j,i-1);
                Real sR = q(m,n,k,j,i+1) - q(m,n,k,j,i);

                if (ql(n,i+1) < 0.0 || qr(n,i) < 0.0 ||
                    WbGasExtremum(eos, sL, sR, q0_im1, q0_i, q0_ip1)) {
                    PLM(q(m,n,k,j,i-1), q(m,n,k,j,i), q(m,n,k,j,i+1), ql(n,i+1), qr(n,i));
                }
            });
          } else {
            par_for_inner(member, il, iu, [&](const int i) {
              PLM(q(m,n,k,j,i-1), q(m,n,k,j,i), q(m,n,k,j,i+1), ql(n,i+1), qr(n,i));
            });
          }
        }
        return;
      }

    //-----------------------------------------------------------------------------------
    //! \fn WbStaticPiecewiseLinearDerX1
    //! \brief static well-balanced reconstruction of the derived thermodynamic variables.
    //!
    //! The static scheme reconstructs the perturbation of the primitives about a
    //! problem-generator-supplied background and adds the background back at the faces.
    //! Under a general EOS the pressure the Riemann solver sees comes from wder, not from
    //! the reconstructed primitives, so it needs the same treatment or the stratified
    //! part
    //! of the pressure goes through plain PLM and the deviation reconstruction buys
    //! nothing. The background pressure is not written as (gamma-1)*e_bg -- it depends on
    //! the background density too -- but neither is it asked of the EOS here: the
    //! background is static, so its pressure is evaluated once into pwb/pfwb at startup
    //! by SetWbBackgroundPressure. Under a general EOS each of these five reads would
    //! otherwise be a temperature root find, in every cell of every stage.

    KOKKOS_INLINE_FUNCTION
    static void WbStaticPiecewiseLinearDerX1(TeamMember_t const &member,
         const int m, const int k, const int j, const int il, const int iu,
         const DvceArray4D<Real> &pwb, const DvceArray4D<Real> &pfwb,
         const DvceArray5D<Real> &qd, ScrArray2D<Real> &dl, ScrArray2D<Real> &dr) {
      int nvar = qd.extent_int(1);
      for (int n=0; n<nvar; ++n) {
        if (n == (IDPR)) {
          par_for_inner(member, il, iu, [&](const int i) {
            Real q0_im1 = pwb(m,k,j,i-1);
            Real q0_i   = pwb(m,k,j,i);
            Real q0_ip1 = pwb(m,k,j,i+1);

            PLM(qd(m,n,k,j,i-1) - q0_im1, qd(m,n,k,j,i) - q0_i,
                qd(m,n,k,j,i+1) - q0_ip1, dl(n,i+1), dr(n,i));

            dl(n,i+1) += pfwb(m,k,j,i+1);
            dr(n,i) += pfwb(m,k,j,i);
          });
        } else {
          par_for_inner(member, il, iu, [&](const int i) {
            PLM(qd(m,n,k,j,i-1), qd(m,n,k,j,i), qd(m,n,k,j,i+1), dl(n,i+1), dr(n,i));
          });
        }
      }
      return;
    }

    //-----------------------------------------------------------------------------------
    //! \fn WbStaticPiecewiseLinearDerX2
    //! \brief static well-balanced reconstruction of the derived thermodynamic variables.
    //!
    //! The static scheme reconstructs the perturbation of the primitives about a
    //! problem-generator-supplied background and adds the background back at the faces.
    //! Under a general EOS the pressure the Riemann solver sees comes from wder, not from
    //! the reconstructed primitives, so it needs the same treatment or the stratified
    //! part
    //! of the pressure goes through plain PLM and the deviation reconstruction buys
    //! nothing. The background pressure is not written as (gamma-1)*e_bg -- it depends on
    //! the background density too -- but neither is it asked of the EOS here: the
    //! background is static, so its pressure is evaluated once into pwb/pfwb at startup
    //! by SetWbBackgroundPressure. Under a general EOS each of these five reads would
    //! otherwise be a temperature root find, in every cell of every stage.

    KOKKOS_INLINE_FUNCTION
    static void WbStaticPiecewiseLinearDerX2(TeamMember_t const &member,
         const int m, const int k, const int j, const int il, const int iu,
         const DvceArray4D<Real> &pwb, const DvceArray4D<Real> &pfwb,
         const DvceArray5D<Real> &qd, ScrArray2D<Real> &dl, ScrArray2D<Real> &dr) {
      int nvar = qd.extent_int(1);
      for (int n=0; n<nvar; ++n) {
        if (n == (IDPR)) {
          par_for_inner(member, il, iu, [&](const int i) {
            Real q0_jm1 = pwb(m,k,j-1,i);
            Real q0_j   = pwb(m,k,j,i);
            Real q0_jp1 = pwb(m,k,j+1,i);

            PLM(qd(m,n,k,j-1,i) - q0_jm1, qd(m,n,k,j,i) - q0_j,
                qd(m,n,k,j+1,i) - q0_jp1, dl(n,i), dr(n,i));

            dl(n,i) += pfwb(m,k,j+1,i);
            dr(n,i) += pfwb(m,k,j,i);
          });
        } else {
          par_for_inner(member, il, iu, [&](const int i) {
            PLM(qd(m,n,k,j-1,i), qd(m,n,k,j,i), qd(m,n,k,j+1,i), dl(n,i), dr(n,i));
          });
        }
      }
      return;
    }

    //-----------------------------------------------------------------------------------
    //! \fn WbStaticPiecewiseLinearDerX3
    //! \brief static well-balanced reconstruction of the derived thermodynamic variables.
    //!
    //! The static scheme reconstructs the perturbation of the primitives about a
    //! problem-generator-supplied background and adds the background back at the faces.
    //! Under a general EOS the pressure the Riemann solver sees comes from wder, not from
    //! the reconstructed primitives, so it needs the same treatment or the stratified
    //! part
    //! of the pressure goes through plain PLM and the deviation reconstruction buys
    //! nothing. The background pressure is not written as (gamma-1)*e_bg -- it depends on
    //! the background density too -- but neither is it asked of the EOS here: the
    //! background is static, so its pressure is evaluated once into pwb/pfwb at startup
    //! by SetWbBackgroundPressure. Under a general EOS each of these five reads would
    //! otherwise be a temperature root find, in every cell of every stage.

    KOKKOS_INLINE_FUNCTION
    static void WbStaticPiecewiseLinearDerX3(TeamMember_t const &member,
         const int m, const int k, const int j, const int il, const int iu,
         const DvceArray4D<Real> &pwb, const DvceArray4D<Real> &pfwb,
         const DvceArray5D<Real> &qd, ScrArray2D<Real> &dl, ScrArray2D<Real> &dr) {
      int nvar = qd.extent_int(1);
      for (int n=0; n<nvar; ++n) {
        if (n == (IDPR)) {
          par_for_inner(member, il, iu, [&](const int i) {
            Real q0_km1 = pwb(m,k-1,j,i);
            Real q0_k   = pwb(m,k,j,i);
            Real q0_kp1 = pwb(m,k+1,j,i);

            PLM(qd(m,n,k-1,j,i) - q0_km1, qd(m,n,k,j,i) - q0_k,
                qd(m,n,k+1,j,i) - q0_kp1, dl(n,i), dr(n,i));

            dl(n,i) += pfwb(m,k+1,j,i);
            dr(n,i) += pfwb(m,k,j,i);
          });
        } else {
          par_for_inner(member, il, iu, [&](const int i) {
            PLM(qd(m,n,k-1,j,i), qd(m,n,k,j,i), qd(m,n,k+1,j,i), dl(n,i), dr(n,i));
          });
        }
      }
      return;
    }

    //-----------------------------------------------------------------------------------
    //! \fn WbPiecewiseLinearDerX1/X2/X3
    //! \brief well-balanced reconstruction of the DERIVED thermodynamic variables.
    //!
    //! Under a general EOS the Riemann solvers do not recompute pressure from the
    //! reconstructed (d,e); they read it from wder, which is reconstructed to the
    //! interfaces independently. Reconstructing d and e in deviation form while leaving
    //! pressure to plain PLM would leave the whole hydrostatic gradient in the pressure
    //! the solver actually sees, and the scheme would not be balanced at all. So the
    //! pressure channel gets the same deviation treatment, against the pressure of the
    //! same background. Gamma_1 is left alone: it is a smooth O(1) quantity that is not
    //! stratified over many scale heights, so plain PLM is appropriate.
    //!
    //! These are only ever called for a general EOS; an ideal gas allocates no wder.

    KOKKOS_INLINE_FUNCTION
    static void WbPiecewiseLinearDerX1(TeamMember_t const &member,
         const EOS_Data &eos, const WBOption wb_option,
         const int m, const int k, const int j, const int il, const int iu,
         const DvceArray5D<Real> &q, const DvceArray5D<Real> &qd,
         const DvceArray4D<Real> &phicc, const DvceArray4D<Real> &phi,
         const DvceArray5D<Real> &wbq0,
         ScrArray2D<Real> &dl, ScrArray2D<Real> &dr) {
      int nvar = qd.extent_int(1);
      for (int n=0; n<nvar; ++n) {
        if (n == (IDPR)) {
          par_for_inner(member, il, iu, [&](const int i) {
            Real q0_im1, q0_imh, q0_i, q0_iph, q0_ip1;
            WBReadCache(wbq0, WBVar::wb_pres, m, k, j, i,
                     q0_im1, q0_imh, q0_i, q0_iph, q0_ip1);

            Real q1_im1, q1_i, q1_ip1;
            WBFaceDev(wbq0, eos.wb_face_dev, WBVar::wb_pres, m, k, j, i,
                      qd(m,n,k,j,i-1), qd(m,n,k,j,i), qd(m,n,k,j,i+1),
                      q0_im1, q0_imh, q0_i, q0_iph, q0_ip1, q1_im1, q1_i, q1_ip1);

            PLM(q1_im1, q1_i, q1_ip1, dl(n,i+1), dr(n,i));

            dl(n,i+1) += q0_iph;
            dr(n,i)   += q0_imh;

            // fall back to plain reconstruction where the deviation form misbehaves,
            // matching what the primitive channels do
            Real sL = qd(m,n,k,j,i)   - qd(m,n,k,j,i-1);
            Real sR = qd(m,n,k,j,i+1) - qd(m,n,k,j,i);
            if (dl(n,i+1) < 0.0 || dr(n,i) < 0.0 ||
                WbGasExtremum(eos, sL, sR, q0_im1, q0_i, q0_ip1)) {
              PLM(qd(m,n,k,j,i-1), qd(m,n,k,j,i), qd(m,n,k,j,i+1), dl(n,i+1), dr(n,i));
            }
          });
        } else {
          par_for_inner(member, il, iu, [&](const int i) {
            PLM(qd(m,n,k,j,i-1), qd(m,n,k,j,i), qd(m,n,k,j,i+1), dl(n,i+1), dr(n,i));
          });
        }
      }
      return;
    }

    KOKKOS_INLINE_FUNCTION
    static void PLM_nonuniform(const Real &q_im1, const Real &q_i, const Real &q_ip1,
                        const Real &dxL, const Real &dxR,
                        const Real &dxLh, const Real &dxRh,
                        Real &ql_ip1, Real &qr_i) {
      Real cL = dxL/dxLh;
      Real cR = dxR/dxRh;

      // Left/right slopes (properly scaled)
      Real sL = (q_i   - q_im1) / dxL;
      Real sR = (q_ip1 - q_i  ) / dxR;

      // modified van Leer (Mignone 2014)
      Real slope = sL*sR*(cR*sL+cL*sR) / (SQR(sL)+(cR+cL-2.0)*sL*sR+SQR(sR));
      slope = (sL * sR > 0.0) ? slope : 0.0;

      // Reconstruct to faces
      ql_ip1 = q_i + slope * dxRh;
      qr_i   = q_i - slope * dxLh;
      return;
    }

    KOKKOS_INLINE_FUNCTION
    static void GridPiecewiseLinearX1(TeamMember_t const &member, const EOS_Data &eos,
         const WBOption wb_option,
         const bool use_wb_rho, const bool use_wellbalance_dynamic, const bool use_wb_x1,
         const Real wb_rmax,
         const int m, const int k, const int j,
         const int il, const int iu, const DvceArray5D<Real> &q,
         const DvceArray2D<Real> &xv, const DvceArray2D<Real> &xf,
         const DvceArray4D<Real> &phicc, const DvceArray4D<Real> &phi,
         const DvceArray5D<Real> &wbq0, const bool hyd,
        ScrArray2D<Real> &ql, ScrArray2D<Real> &qr, const bool wb_noext = false,
        const Real wb_phimax = 1.0e300) {
      Real gamma = eos.gamma;
      int nvar = q.extent_int(1);
      for (int n=0; n<nvar; ++n) {
          if ((n == (IEN) || (n == (IDN) && use_wb_rho))
              && use_wellbalance_dynamic && use_wb_x1 && hyd) {
            par_for_inner(member, il, iu, [&](const int i) {
              Real x_im1  = xv(m,i-1);
              Real x_imh  = xf(m,i);
              Real x_i    = xv(m,i);
              Real x_iph  = xf(m,i+1);
              Real x_ip1  = xv(m,i+1);
              Real dxLh = x_i-x_imh;
              Real dxRh = x_iph-x_i;
              Real dxL = x_i-x_im1;
              Real dxR = x_ip1-x_i;

              // above wb_rmax the background is meaningless (see MHD::wb_rmax),
              // so this cell reconstructs its state
              // directly, like the non-well-balanced branch below. Per CELL, not per
              // MeshBlock: a radial block spans both.
              if ((wb_rmax > 0.0 && x_i > wb_rmax) || phicc(m,k,j,i) > wb_phimax) {
                PLM_nonuniform(q(m,n,k,j,i-1), q(m,n,k,j,i), q(m,n,k,j,i+1),
                               dxL, dxR, dxLh, dxRh, ql(n,i+1), qr(n,i));
                return;
              }

              Real q0_im1, q0_ip1, q0_imh, q0_iph, q0_i;
              WBReadCache(wbq0, (n == (IEN)) ? WBVar::wb_eint : WBVar::wb_dens,
                     m, k, j, i,
                     q0_im1, q0_imh, q0_i, q0_iph, q0_ip1);

              Real q1_im1, q1_i, q1_ip1;
              WBFaceDev(wbq0, eos.wb_face_dev,
                        (n == (IEN)) ? WBVar::wb_eint : WBVar::wb_dens, m, k, j, i,
                        q(m,n,k,j,i-1), q(m,n,k,j,i), q(m,n,k,j,i+1),
                        q0_im1, q0_imh, q0_i, q0_iph, q0_ip1, q1_im1, q1_i, q1_ip1);

              PLM_nonuniform(q1_im1, q1_i, q1_ip1, dxL, dxR, dxLh, dxRh,
                             ql(n,i+1), qr(n,i));

              ql(n,i+1) += q0_iph;
              qr(n,i) += q0_imh;

                // Left/right slopes (properly scaled)
                Real sL = (q(m,n,k,j,i)   - q(m,n,k,j,i-1)) / dxL;
                Real sR = (q(m,n,k,j,i+1) - q(m,n,k,j,i)  ) / dxR;

                if (eos.wb_plm_smooth) {   // continuous (reconstruct/wb_plm_blend.hpp)
                  Real pl_, pr_;
                  PLM_nonuniform(q(m,n,k,j,i-1), q(m,n,k,j,i),
                                 q(m,n,k,j,i+1), dxL, dxR, dxLh, dxRh, pl_, pr_);
                  wbplm::WbPlmBlend(q(m,n,k,j,i), sL, sR, pl_, pr_,
                                    ql(n,i+1), qr(n,i));
                } else if (ql(n,i+1) < 0.0 || qr(n,i) < 0.0 ||
                           (!wb_noext &&
                            WbGasExtremum(eos, sL, sR, q0_im1, q0_i, q0_ip1))) {
                    PLM_nonuniform(q(m,n,k,j,i-1), q(m,n,k,j,i),
                                   q(m,n,k,j,i+1), dxL, dxR, dxLh, dxRh, ql(n,i+1),
                                   qr(n,i));
                }
                if (eos.wb_plm_range) {
                  wbplm::WbPlmRange(q(m,n,k,j,i-1), q(m,n,k,j,i),
                                    q(m,n,k,j,i+1), ql(n,i+1), qr(n,i));
                }
            });
          } else {
            par_for_inner(member, il, iu, [&](const int i) {
              Real x_im1  = xv(m,i-1);
              Real x_imh  = xf(m,i);
              Real x_i    = xv(m,i);
              Real x_iph  = xf(m,i+1);
              Real x_ip1  = xv(m,i+1);
              Real dxLh = x_i-x_imh;
              Real dxRh = x_iph-x_i;
              Real dxL = x_i-x_im1;
              Real dxR = x_ip1-x_i;

              PLM_nonuniform(q(m,n,k,j,i-1), q(m,n,k,j,i), q(m,n,k,j,i+1),
                             dxL, dxR, dxLh, dxRh, ql(n,i+1), qr(n,i));
            });
          }
      }
      return;
    }

    KOKKOS_INLINE_FUNCTION
    static void GridPiecewiseLinearX2(TeamMember_t const &member, const int m,
                                      const int k, const int j, const int il,
                                      const int iu,
        const DvceArray5D<Real> &q, const DvceArray2D<Real> &xv,
        const DvceArray2D<Real> &xf,
        ScrArray2D<Real> &ql_jp1, ScrArray2D<Real> &qr_j) {
      Real x_jm1  = xv(m,j-1);
      Real x_jmh  = xf(m,j);
      Real x_j    = xv(m,j);
      Real x_jph  = xf(m,j+1);
      Real x_jp1  = xv(m,j+1);
      Real dxLh = x_j-x_jmh;
      Real dxRh = x_jph-x_j;
      Real dxL = x_j-x_jm1;
      Real dxR = x_jp1-x_j;
      int nvar = q.extent_int(1);
      for (int n=0; n<nvar; ++n) {
        par_for_inner(member, il, iu, [&](const int i) {
          PLM_nonuniform(q(m,n,k,j-1,i), q(m,n,k,j,i), q(m,n,k,j+1,i), dxL, dxR,
                         dxLh, dxRh, ql_jp1(n,i), qr_j(n,i));
        });
      }
      return;
    }

    KOKKOS_INLINE_FUNCTION
    static void GridPiecewiseLinearX3(TeamMember_t const &member, const int m,
                                      const int k, const int j, const int il,
                                      const int iu,
        const DvceArray5D<Real> &q, const DvceArray2D<Real> &xv,
        const DvceArray2D<Real> &xf,
        ScrArray2D<Real> &ql_kp1, ScrArray2D<Real> &qr_k) {
      Real x_km1  = xv(m,k-1);
      Real x_kmh  = xf(m,k);
      Real x_k    = xv(m,k);
      Real x_kph  = xf(m,k+1);
      Real x_kp1  = xv(m,k+1);
      Real dxLh = x_k-x_kmh;
      Real dxRh = x_kph-x_k;
      Real dxL = x_k-x_km1;
      Real dxR = x_kp1-x_k;
      int nvar = q.extent_int(1);
      for (int n=0; n<nvar; ++n) {
        par_for_inner(member, il, iu, [&](const int i) {
          PLM_nonuniform(q(m,n,k-1,j,i), q(m,n,k,j,i), q(m,n,k+1,j,i), dxL, dxR,
                         dxLh, dxRh, ql_kp1(n,i), qr_k(n,i));
        });
      }
      return;
    }

    //-----------------------------------------------------------------------------------
    //! \fn GridPiecewiseLinearDerX1
    //! \brief non-uniform-grid counterpart of WbPiecewiseLinearDerX1, for the derived
    //! thermodynamic variables on a spherical-polar mesh. GridPiecewiseLinearX2/X3 are
    //! already generic in the array they reconstruct and do no well-balancing, so wder
    //! can
    //! be passed to them directly; only x1 needs its own version.

    KOKKOS_INLINE_FUNCTION
    static void GridPiecewiseLinearDerX1(TeamMember_t const &member,
         const EOS_Data &eos, const WBOption wb_option,
         const bool use_wellbalance_dynamic, const bool use_wb_x1,
         const Real wb_rmax,
         const bool use_wb_static_perturb,
         const DvceArray4D<Real> &pwb, const DvceArray4D<Real> &pfwb,
         const int m, const int k, const int j, const int il, const int iu,
         const DvceArray5D<Real> &q, const DvceArray5D<Real> &qd,
         const DvceArray2D<Real> &xv, const DvceArray2D<Real> &xf,
         const DvceArray4D<Real> &phicc, const DvceArray4D<Real> &phi,
         const DvceArray5D<Real> &wbq0,
         ScrArray2D<Real> &dl, ScrArray2D<Real> &dr,
         const Real wb_phimax = 1.0e300) {
      int nvar = qd.extent_int(1);
      for (int n=0; n<nvar; ++n) {
        par_for_inner(member, il, iu, [&](const int i) {
          Real x_im1  = xv(m,i-1);
          Real x_imh  = xf(m,i);
          Real x_i    = xv(m,i);
          Real x_iph  = xf(m,i+1);
          Real x_ip1  = xv(m,i+1);
          Real dxLh = x_i-x_imh;
          Real dxRh = x_iph-x_i;
          Real dxL = x_i-x_im1;
          Real dxR = x_ip1-x_i;

          // the STATIC background is a field the problem generator supplied, so it
          // needs no cache walk: subtract it, reconstruct the deviation on this grid's
          // own non-uniform stencil, and add the FACE background back. See the twin in
          // Hydro::GridPiecewiseLinearDerX1.
          if (n == (IDPR) && use_wb_static_perturb) {
            const Real q0_im1 = pwb(m,k,j,i-1);
            const Real q0_i   = pwb(m,k,j,i);
            const Real q0_ip1 = pwb(m,k,j,i+1);
            PLM_nonuniform(qd(m,n,k,j,i-1) - q0_im1, qd(m,n,k,j,i) - q0_i,
                           qd(m,n,k,j,i+1) - q0_ip1, dxL, dxR, dxLh, dxRh,
                           dl(n,i+1), dr(n,i));
            dl(n,i+1) += pfwb(m,k,j,i+1);
            dr(n,i)   += pfwb(m,k,j,i);
            return;
          }
          // the radius cutoffs have to match the primitive reconstruction just above,
          // or the Riemann solver would see a deviation pressure in a cell whose
          // primitives were reconstructed in full
          if (n == (IDPR) && use_wellbalance_dynamic && use_wb_x1 &&
              !(wb_rmax > 0.0 && x_i > wb_rmax) &&
              !(phicc(m,k,j,i) > wb_phimax)) {
            Real q0_im1, q0_imh, q0_i, q0_iph, q0_ip1;
            WBReadCache(wbq0, WBVar::wb_pres, m, k, j, i,
                     q0_im1, q0_imh, q0_i, q0_iph, q0_ip1);

            Real q1_im1, q1_i, q1_ip1;
            WBFaceDev(wbq0, eos.wb_face_dev, WBVar::wb_pres, m, k, j, i,
                      qd(m,n,k,j,i-1), qd(m,n,k,j,i), qd(m,n,k,j,i+1),
                      q0_im1, q0_imh, q0_i, q0_iph, q0_ip1, q1_im1, q1_i, q1_ip1);

            PLM_nonuniform(q1_im1, q1_i, q1_ip1, dxL, dxR, dxLh, dxRh,
                           dl(n,i+1), dr(n,i));

            dl(n,i+1) += q0_iph;
            dr(n,i)   += q0_imh;

            Real sL = (qd(m,n,k,j,i)   - qd(m,n,k,j,i-1)) / dxL;
            Real sR = (qd(m,n,k,j,i+1) - qd(m,n,k,j,i)  ) / dxR;
            if (eos.wb_plm_smooth) {   // continuous (reconstruct/wb_plm_blend.hpp)
              Real pl_, pr_;
              PLM_nonuniform(qd(m,n,k,j,i-1), qd(m,n,k,j,i), qd(m,n,k,j,i+1),
                             dxL, dxR, dxLh, dxRh, pl_, pr_);
              wbplm::WbPlmBlend(qd(m,n,k,j,i), sL, sR, pl_, pr_,
                                dl(n,i+1), dr(n,i));
            } else if (dl(n,i+1) < 0.0 || dr(n,i) < 0.0
                       || WbGasExtremum(eos, sL, sR, q0_im1, q0_i, q0_ip1)) {
              PLM_nonuniform(qd(m,n,k,j,i-1), qd(m,n,k,j,i), qd(m,n,k,j,i+1),
                             dxL, dxR, dxLh, dxRh, dl(n,i+1), dr(n,i));
            }
            if (eos.wb_plm_range) {
              wbplm::WbPlmRange(qd(m,n,k,j,i-1), qd(m,n,k,j,i), qd(m,n,k,j,i+1),
                                dl(n,i+1), dr(n,i));
            }
          } else {
            PLM_nonuniform(qd(m,n,k,j,i-1), qd(m,n,k,j,i), qd(m,n,k,j,i+1),
                           dxL, dxR, dxLh, dxRh, dl(n,i+1), dr(n,i));
          }
        });
      }
      return;
    }

    //-----------------------------------------------------------------------------------
    //! \fn getWBq0
    //! \brief background values of ONE reconstruction channel at the five stencil points
    //! {i-1, i-1/2, i, i+1/2, i+1}. Dispatches to the ideal-gas closed forms in
    //! getWBerho below, or, for a general EOS, to the integrated background in
    //! utils/wb_background.hpp. Every well-balanced reconstruction and every
    //! gravitational source term must go through here, so that the background subtracted
    //! before reconstruction and the background differenced by the source term are the
    //! same object -- that consistency, not the background's accuracy, is what makes the
    //! scheme well balanced.

    KOKKOS_INLINE_FUNCTION
    static void getWBq0(const EOS_Data &eos, const WBOption wb_option, const int var,
                const Real &rho_im1, const Real &rho_i, const Real &rho_ip1,
                const Real &e_im1, const Real &e_i, const Real &e_ip1,
                const Real &phi_im1, const Real &phi_imh, const Real &phi_i,
                const Real &phi_iph, const Real &phi_ip1,
                Real &q0_im1, Real &q0_imh, Real &q0_i, Real &q0_iph, Real &q0_ip1,
                const Real t_im1c = -1.0, const Real t_ic = -1.0,
                const Real t_ip1c = -1.0, const bool clamp_dt = false) {
      if (eos.IsGeneral()) {
        WBState s_im1, s_imh, s_i, s_iph, s_ip1;
        WBBackgroundStencil(eos, wb_option, rho_im1, rho_i, rho_ip1, e_im1, e_i, e_ip1,
                            phi_im1, phi_imh, phi_i, phi_iph, phi_ip1,
                            s_im1, s_imh, s_i, s_iph, s_ip1, t_im1c, t_ic, t_ip1c);
        if (var == WBVar::wb_dens) {
          q0_im1 = s_im1.d; q0_imh = s_imh.d; q0_i = s_i.d;
          q0_iph = s_iph.d; q0_ip1 = s_ip1.d;
        } else if (var == WBVar::wb_eint) {
          q0_im1 = s_im1.e; q0_imh = s_imh.e; q0_i = s_i.e;
          q0_iph = s_iph.e; q0_ip1 = s_ip1.e;
        } else {
          q0_im1 = s_im1.p; q0_imh = s_imh.p; q0_i = s_i.p;
          q0_iph = s_iph.p; q0_ip1 = s_ip1.p;
        }
      } else {
        // ideal gas: unchanged closed forms. The pressure channel is never reconstructed
        // for an ideal gas (nder is 0), but p = (gamma-1)e keeps this total anyway.
        int n = (var == WBVar::wb_dens) ? IDN : IEN;
        getWBerho(n, eos.gamma, wb_option, rho_im1, rho_i, rho_ip1, e_im1, e_i, e_ip1,
                  phi_im1, phi_imh, phi_i, phi_iph, phi_ip1,
                  q0_im1, q0_imh, q0_i, q0_iph, q0_ip1, clamp_dt);
        if (var == WBVar::wb_pres) {
          Real gm1 = eos.gamma - 1.0;
          q0_im1 *= gm1; q0_imh *= gm1; q0_i *= gm1; q0_iph *= gm1; q0_ip1 *= gm1;
        }
      }
      return;
    }

    KOKKOS_INLINE_FUNCTION
    static void getWBerho(const int &n, const Real &gamma, const WBOption wb_option,
                const Real &rho_im1, const Real &rho_i, const Real &rho_ip1,
                const Real &e_im1, const Real &e_i, const Real &e_ip1,
                const Real &phi_im1, const Real &phi_imh,
                const Real &phi_i, const Real &phi_iph, const Real &phi_ip1,
                Real &q0_im1, Real &q0_imh, Real &q0_i, Real &q0_iph, Real &q0_ip1,
                const bool clamp_dt = false) {
      const auto wb_option_ = wb_option;
      int wb_option_num;
      Real igm1 = 1.0/(gamma-1.0);
      Real gigm1 = gamma*igm1;
      Real gm1ig = (gamma-1.0)/gamma;
      Real ig = 1.0/gamma;

      switch (wb_option_) {
        case WBOption::isodensity:
          {
            wb_option_num = 0;
          }
          break;
        case WBOption::isothermal:
          {
            wb_option_num = 1;
          }
          break;
        case WBOption::isentropic:
          {
            wb_option_num = 2;
          }
          break;
        case WBOption::isentropic_dt:
          {
            wb_option_num = 2;   // gamma law: the closed-form isentrope is exact
          }
          break;
        case WBOption::polytropic:
          {
            // LOCAL POLYTROPE, closed form for a gamma law, T = p/d = (gamma-1) e/d.
            // Walked in two segments like the other branches: anchor -> interface, then
            // interface -> neighbour continuing from the interface state.
            // T LINEAR in Phi with slope b is the exact polytrope:
            // d(dT)/dPhi = -d => dln d/dPhi = -(1 + b)/T => d = d_0 (T/T_0)^(-(1+b)/b)
            // (isothermal, b -> 0: d = d_0 exp(-dPhi/T_0)); e = d T/(gamma-1).
            // b per side, centred or one-sided by Phi's monotonicity (WBPolySlopes)
            const Real gm1_ = gamma - 1.0;
            const Real t_i = gm1_*e_i/rho_i;
            Real b_m, b_p;
            WBPolySlopes(phi_im1, phi_imh, phi_i, phi_iph, phi_ip1, gm1_*e_im1/rho_im1,
                         t_i, gm1_*e_ip1/rho_ip1, b_m, b_p);
            // clamp_dt (<mhd>/wb_clamp_ideal, x1 cache only): BOUND THE TEMPERATURE
            // EXTRAPOLATION as the general-EOS walk does (wb_background.hpp): limit the
            // DECREASE of T over a segment to half the starting temperature, so a small
            // positive t1 cannot overflow pow(t1/t0, -(1+b)/b) across a steep T jump;
            // the branch degrades toward its isothermal member instead.
            // Where the clamp does not bite, be IS b bit for bit.
            auto step = [&](const Real b, const Real d0, const Real t0, const Real dphi,
                            Real &d1, Real &t1) {
              const Real be = (clamp_dt && b*dphi < -0.5*t0) ? (-0.5*t0/dphi) : b;
              t1 = t0 + be*dphi;
              if (fabs(be) > 1.0e-10 && t1 > 0.0) {
                d1 = d0*pow(t1/t0, -(1.0 + be)/be);
              } else {
                t1 = t0;
                d1 = d0*exp(-dphi/t0);
              }
            };
            Real d_imh, t_imh, d_iph, t_iph, d_im1, t_im1, d_ip1, t_ip1;
            step(b_m, rho_i, t_i, phi_imh - phi_i, d_imh, t_imh);
            step(b_p, rho_i, t_i, phi_iph - phi_i, d_iph, t_iph);
            step(b_m, d_imh, t_imh, phi_im1 - phi_imh, d_im1, t_im1);
            step(b_p, d_iph, t_iph, phi_ip1 - phi_iph, d_ip1, t_ip1);
            if (n == (IEN)) {
              q0_i = e_i;
              q0_imh = d_imh*t_imh*igm1; q0_iph = d_iph*t_iph*igm1;
              q0_im1 = d_im1*t_im1*igm1; q0_ip1 = d_ip1*t_ip1*igm1;
            } else {
              q0_i = rho_i;
              q0_imh = d_imh; q0_iph = d_iph; q0_im1 = d_im1; q0_ip1 = d_ip1;
            }
            return;
          }
        case WBOption::adaptive:
        case WBOption::adaptive_fast:
          {
            Real dTdivT = fabs((e_ip1/rho_ip1 - e_im1/rho_im1) / (e_i/rho_i));
            Real dsdivs = fabs((e_ip1/pow(rho_ip1,gamma)
                                - e_im1/pow(rho_im1,gamma)) / (e_i/pow(rho_i,gamma)));
            if (dTdivT > dsdivs) {
              wb_option_num = 2;
            } else {
              wb_option_num = 1;
            }
          }
          break;
        default:
          break;
      }

      Real factor_im1, factor_i, factor_ip1;
      if (n == (IEN)) {    // reconstructing e
        if (wb_option_num == 0) {
          factor_im1 = rho_im1*igm1;
          factor_i = rho_i*igm1;
          factor_ip1 = rho_ip1*igm1;
          q0_i = e_i;
        } else if (wb_option_num == 1) {
          factor_im1 = rho_im1/e_im1*igm1;
          factor_i = rho_i/e_i*igm1;
          factor_ip1 = rho_ip1/e_ip1*igm1;
          q0_i = log(e_i);
        } else {
          factor_im1 = rho_im1/pow(e_im1,ig)*ig;
          factor_i = rho_i/pow(e_i,ig)*ig;
          factor_ip1 = rho_ip1/pow(e_ip1,ig)*ig;
          q0_i = pow(e_i,gm1ig);
        }
      } else {    // reconstructing rho
        if (wb_option_num == 0) {
          q0_im1 = 0.0;
          q0_ip1 = 0.0;
          q0_imh = 0.0;
          q0_iph = 0.0;
          q0_i = 0.0;
          return;
        } else if (wb_option_num == 1) {
          factor_im1 = rho_im1/e_im1*igm1;
          factor_i = rho_i/e_i*igm1;
          factor_ip1 = rho_ip1/e_ip1*igm1;
          q0_i = log(rho_i);
        } else {
          factor_im1 = pow(rho_im1,gamma)/e_im1*ig;
          factor_i = pow(rho_i,gamma)/e_i*ig;
          factor_ip1 = pow(rho_ip1,gamma)/e_ip1*ig;
          q0_i = pow(rho_i,gamma-1.0);
        }
      }

      Real dphi_im1 = phi_imh-phi_im1;
      Real dphi_imh = phi_i-phi_imh;
      Real dphi_i = phi_iph-phi_i;
      Real dphi_iph = phi_ip1-phi_iph;

      q0_im1 = q0_i + factor_im1 * dphi_im1 + factor_i * dphi_imh;
      q0_ip1 = q0_i - factor_i * dphi_i - factor_ip1 * dphi_iph;
      q0_imh = q0_i + factor_i * dphi_imh;
      q0_iph = q0_i - factor_i * dphi_i;

      if (n == (IEN)) {    // reconstructing e
        q0_i = e_i;
        if (wb_option_num == 1) {
          q0_im1 = exp(q0_im1);
          q0_ip1 = exp(q0_ip1);
          q0_imh = exp(q0_imh);
          q0_iph = exp(q0_iph);
        }
        if (wb_option_num == 2) {
          q0_im1 = pow(q0_im1,gigm1);
          q0_ip1 = pow(q0_ip1,gigm1);
          q0_imh = pow(q0_imh,gigm1);
          q0_iph = pow(q0_iph,gigm1);
        }
      } else {    // reconstructing rho
        q0_i = rho_i;
        if (wb_option_num == 1) {
          q0_im1 = exp(q0_im1);
          q0_ip1 = exp(q0_ip1);
          q0_imh = exp(q0_imh);
          q0_iph = exp(q0_iph);
        }
        if (wb_option_num == 2) {
          q0_im1 = pow(q0_im1,igm1);
          q0_ip1 = pow(q0_ip1,igm1);
          q0_imh = pow(q0_imh,igm1);
          q0_iph = pow(q0_iph,igm1);
        }
      }

      return;
    }
};

#endif // RECONSTRUCT_WB_RECON_HPP_
