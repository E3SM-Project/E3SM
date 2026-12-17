#ifndef ZM_INVERT_ENTROPY_IMPL_HPP
#define ZM_INVERT_ENTROPY_IMPL_HPP

#include "zm_functions.hpp" // for ETI only but harmless for GPU

namespace scream {
namespace zm {

/*
 * Implementation of zm invert_entropy. Clients should NOT
 * #include this file, but include zm_functions.hpp instead.
 */

template<typename S, typename D>
KOKKOS_FUNCTION
void Functions<S,D>::invert_entropy(
  // Inputs
  const MemberType& team,
  const Real& s,
  const Real& p,
  const Real& qt,
  const Real& tfg,
  // Outputs
  Real& t,
  Real& qst)
{
  //----------------------------------------------------------------------------
  // Local variables
  bool converged;   // flag for convergence
  Real a, b, c, d = 0, ebr = 0, fa, fb, fc, pbr, qbr, rbr, sbr, xm;

  //----------------------------------------------------------------------------
  // initialize variables
  converged = false;
  t = tfg;            // first guess based on input temperature
  a = tfg-ZMC::bracket_dt; // low bracket
  b = tfg+ZMC::bracket_dt; // high bracket

  fa = entropy(a, p, qt) - s;
  fb = entropy(b, p, qt) - s;

  // Entropy increases with T, so if the initial bracket misses the root, widen
  // it on the side where the root lies, doubling the step each time
  Real step = ZMC::bracket_dt;
  for (int n = 0; n < ZMC::bracket_max_expand && fa*fb > 0; ++n) {
    if (fa > 0) {
      a  = a - step;
      fa = entropy(a, p, qt) - s;
    } else {
      b  = b + step;
      fb = entropy(b, p, qt) - s;
    }
    step *= 2;
  }
  if (!(fa*fb <= 0)) {
    Kokkos::printf("ZM_CONV: INVERT_ENTROPY: failed to bracket the root: "
                   "s=%e p=%e qt=%e tfg=%e a=%e b=%e fa=%e fb=%e\n",
                   s, p, qt, tfg, a, b, fa, fb);
  }
  EKAT_KERNEL_REQUIRE_MSG(fa*fb <= 0, "ZM_CONV: INVERT_ENTROPY: Failed to bracket the root");

  c = b;
  fc = fb;

  //----------------------------------------------------------------------------
  //
  for (int i = 0; i <= ZMC::LOOPMAX; ++i) {

    if ((fb > 0 && fc > 0) || (fb < 0 && fc < 0)) {
      c   = a;
      d   = b-a;
      fc  = fa;
      ebr = d;
    }

    if (std::abs(fc) < std::abs(fb)) {
      a  = b;
      b  = c;
      c  = a;
      fa = fb;
      fb = fc;
      fc = fa;
    }

    Real tolerance = 2*ZMC::tol_eps*std::abs(b) + ZMC::half*ZMC::tol_coeff;
    xm = ZMC::half*(c-b);

    converged = (std::abs(xm) <= tolerance || fb == 0);
    if (converged) break;

    if (std::abs(ebr) >= tolerance && std::abs(fa) > std::abs(fb)) {
      sbr=fb/fa;
      if (a == c) {
        pbr = 2*xm*sbr;
        qbr = 1 - sbr;
      }
      else {
        qbr = fa/fc;
        rbr = fb/fc;
        pbr = sbr*(2*xm*qbr*(qbr-rbr)-(b-a)*(rbr-1));
        qbr = (qbr-1)*(rbr-1)*(sbr-1);
      }

      if (pbr > 0) qbr=-qbr;

      pbr=std::abs(pbr);
      if (2*pbr < Kokkos::min(3*xm*qbr-std::abs(tolerance*qbr), std::abs(ebr*qbr))) {
        ebr = d;
        d = pbr/qbr;
      }
      else {
        d = xm;
        ebr = d;
      }
    }
    else {
      d = xm;
      ebr = d;
    }

    a = b;
    fa = fb;
    if (std::abs(d) > tolerance) {
      b += d;
    }
    else {
      b += Kokkos::copysign(tolerance, xm);
    }

    fb = entropy(b, p, qt) - s;
  }

  t = b;
  Real est; // saturation vapor pressure
  qsat_hPa(t, p, est, qst);

  EKAT_KERNEL_REQUIRE_MSG(converged, "ZM_CONV: INVERT_ENTROPY: Failed to converge");
}

} // namespace zm
} // namespace scream

#endif
