#ifndef RAD_VET_SOLVE_RAD_VET_FACES_HPP_
#define RAD_VET_SOLVE_RAD_VET_FACES_HPP_
//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_faces.hpp
//! \brief the device functions on faces, all of them
//!
//! Each stage solves for E per cell, with face fluxes in terms of E:
//!   F_f = (1-w) [theta (G_f - h c^2 grad(D E)) + (1-theta) A_f]
//!         + w c (h+_f E_L + h-_f E_R)
//! theta = 1/(1 + h c chi_f); A = a E, a_d = v_d + D_db v_b; h+-_f the rays' half-range
//! fluxes over the donor's J; w a smooth function of C1 = <|I - S|>/J.  Cell equation:
//!   E (1 + h c kE) + h div F = E_old + h c kP a T^4.

#include "rad_vet/solve/rad_vet_face_geom.hpp"
#include "rad_vet/solve/rad_vet_face_weights.hpp"
#include "rad_vet/solve/rad_vet_face_stress.hpp"
#include "rad_vet/solve/rad_vet_face_flux.hpp"
#endif  // RAD_VET_SOLVE_RAD_VET_FACES_HPP_
