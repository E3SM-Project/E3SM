#ifndef ZM_ENTROPY_IMPL_HPP
#define ZM_ENTROPY_IMPL_HPP

#include "zm_functions.hpp" // for ETI only but harmless for GPU

namespace scream {
namespace zm {

/*
 * Implementation of zm entropy. Clients should NOT
 * #include this file, but include zm_functions.hpp instead.
 */

template<typename S, typename D>
KOKKOS_FUNCTION
Real Functions<S,D>::entropy(
  // Inputs
  const Real& tk,
  const Real& p,
  const Real& qtot)
{
  //----------------------------------------------------------------------------
  // Purpose: function to calculate entropy following:
  //
  //    Raymond, D. J., and A. M. Blyth, 1992: Extension of the Stochastic Mixing
  //       Model to Cumulonimbus Clouds. J. Atmos. Sci., 49, 1968–1983
  //----------------------------------------------------------------------------

  //----------------------------------------------------------------------------
  // Local variables
  Real qv;    // water vapor mixing ratio
  Real qst;   // saturated vapor mixing ratio
  Real e;     // water vapor pressure
  Real est;   // saturated vapor pressure
  Real L;     // latent heat of vaporization
  //----------------------------------------------------------------------------

  // Calculate latent heat of vaporization - note T is converted to centigrade
  L = PC::LatVap.value - (PC::CpLiq.value - ZMC::cpwv)*(tk - PC::Tmelt.value);

  // Use saturation mixing ratio to partition qtot into vapor part only
  qsat_hPa(tk, p, est, qst);
  qv = Kokkos::min(qtot,qst);
  e = qv*p / (PC::ep_2.value + qv);

  // calculate entropy per unit mass of dry air - Eq. 1. The vapor term
  // qv*log(qv/qst) goes to zero as qv -> 0, so skip it for qv <= 0 to avoid
  // 0*log(0) = NaN (e.g. from unrepaired negative qv in the dCAPE reference state)
  const Real vap_term = (qv > 0) ? qv*PC::RH2O.value*std::log(qv/qst) : Real(0);
  return
    (PC::Cpair.value + Kokkos::max(qtot,Real(0))*PC::CpLiq.value)*std::log(tk/PC::Tmelt.value)
    - PC::Rair.value*std::log( (p-e)/ZMC::pref)
    + L*qv/tk - vap_term;
}

} // namespace zm
} // namespace scream

#endif
