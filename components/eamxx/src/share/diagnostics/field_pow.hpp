#ifndef EAMXX_FIELD_POW_DIAG_HPP
#define EAMXX_FIELD_POW_DIAG_HPP

#include "share/diagnostics/abstract_diagnostic.hpp"

#include "share/util/eamxx_quantity.hpp"

#include <ekat_rational_constant.hpp>

#include <optional>

namespace scream {

/*
 * Raises a base to an exponent, elementwise. One of the two is a field, and the other a
 * constant:
 *  - X^p, a field X raised to a constant p
 *  - a^X, a constant a raised to a field X
 *  - a^p, a constant raised to a constant: the output is a constant too, as the ones BinaryOp
 *    makes (e.g., pow(Rair,2))
 * A field raised to a field is not supported (yet).
 *
 * Parameters:
 *  - base:     the base, as a string: the name of the input field X (Real data type, any
 *              layout), or a constant a (see below).
 *  - exponent: the exponent, as a string: the name of the input field X, or a constant p.
 *              A constant is an integer ('2', '-1'), a fraction 'n/d' of two integers ('1/3',
 *              for p only), or a decimal number ('0.5', '1e-3'), or else the name of a constant:
 *              a physical constant (see BinaryOp), or a rank-0 field made of constants alone,
 *              like the one an expression such as Rair/Cpair makes (it is then an input of the
 *              diagnostic).
 *  - invalid:  for X^p only, what an entry outside the domain of X^p becomes:
 *                nan   (default) whatever the math library returns (NaN or
 *                      inf). With floating point exceptions enabled, this
 *                      traps: use it when X is not expected to be invalid.
 *                mask  the entry is masked out (and set to the fill value)
 *              The domain is X>0; X==0 if p>0; and X<0 if p is an integer (here, one
 *              that is at most INT_MAX in absolute value: a larger one overflows or
 *              underflows anyway).
 *
 * X^p: p cannot be 0, and a constant p must be dimensionless and unscaled. It acts as a
 * decimal: its value is not a fraction (unless it is an integer), so the units rule below
 * applies. The output has units u^p, with u the units of X. A unit is raised to a rational
 * power, so if X is not dimensionless and unscaled, p must be an integer or a
 * fraction 'n/d' (not a decimal like 0.5, which we do not guess a fraction for).
 * Both are exact, with n and d up to INT_MAX. A dimensionless, unscaled X (like
 * kg/kg) has no units to raise, so any p works, and the output is unitless.
 * The data is always computed with the exponent as written ('0.5', or n/d as a double).
 *
 * a^p: as X^p, with a in place of X (and the domain of X^p an error instead of a NaN, since a
 * constant of NaN is no use). A number alone (e.g., 2^3) stays a number, with no units.
 *
 * a^X: a must be positive, so that the result is always real, for any X. Both must be
 * dimensionless and unscaled, and the output is unitless. 'invalid' does not apply.
 *
 * If X has a valid mask, the output has one too, and masked entries of X are
 * not computed (they may hold the fill value). With invalid=nan, the output
 * shares X's mask.
 */

class FieldPow : public AbstractDiagnostic {
public:
  FieldPow (const ekat::Comm &comm, const ekat::ParameterList &params,
            const std::shared_ptr<const AbstractGrid>& grid);

  // The name of the diagnostic CLASS (not the computed field)
  std::string name() const override { return "FieldPow"; }

protected:
#ifdef KOKKOS_ENABLE_CUDA
public:
#endif
  void compute_impl() override;

  void initialize_impl() override;

  std::string m_base_str;       // as written
  std::string m_exponent_str;   // as written

  // The base and exponent, when they are constants (as in BinaryOp). At most one is not: the
  // field to raise (X^p), or to raise to (a^X), which is then not in these.
  std::optional<Quantity<Real>> m_base_scalar;
  std::optional<Quantity<Real>> m_exp_scalar;

  bool        m_mask_invalid = false;
  bool        m_out_masked   = false;
};

} // namespace scream

#endif // EAMXX_FIELD_POW_DIAG_HPP
