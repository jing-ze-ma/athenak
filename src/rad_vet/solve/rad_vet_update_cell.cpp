//========================================================================================
// AthenaK astrophysical fluid dynamics and numerical relativity code
// Copyright(C) 2020 James M. Stone <jmstone@ias.edu> and the Athena code team
// Licensed under the 3-clause BSD License (the "LICENSE")
//========================================================================================
//! \file rad_vet_update_cell.cpp
//! \brief the write-back's kernel over the cells (WbCell), all cases
//!
//!  called from: rad_vet_update.cpp (WbCellRun), rad_vet_update_cell.hpp (WbCellRun)

#include <type_traits>

#include "rad_vet/solve/rad_vet_update_cell.hpp"

namespace radvet {

template <typename SA, typename SH, bool prb>
void WbCellRun(const WbCell<SA, SH, prb> &f, const int nmb1, const int ke, const int je,
               const int ie) {
  SolveFor(prb ? "cln_wbprb" : "cln_wbcell", nmb1, f.ks, ke, f.js, je, f.is, ie, f);
}

// (WithCase's three cases)
#define VET_WB_CELL(C, prb) template void WbCellRun(const WbCell< \
    std::remove_const_t<std::remove_pointer_t<decltype(C::As(nullptr))>>, \
    std::remove_const_t<std::remove_pointer_t<decltype(C::As<1>(nullptr))>>, prb> &, \
    const int, const int, const int, const int)
VET_WB_CELL(AnyCase, false);
VET_WB_CELL(AnyCase, true);
VET_WB_CELL(StarCase<false>, false);
VET_WB_CELL(StarCase<false>, true);
VET_WB_CELL(StarCase<true>, false);
VET_WB_CELL(StarCase<true>, true);
#undef VET_WB_CELL

}  // namespace radvet
