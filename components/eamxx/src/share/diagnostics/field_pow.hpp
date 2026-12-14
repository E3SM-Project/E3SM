#ifndef EAMXX_FIELD_POW_DIAG_HPP
#define EAMXX_FIELD_POW_DIAG_HPP

#include "share/diagnostics/abstract_diagnostic.hpp"

#include "share/util/eamxx_quantity.hpp"

#include <ekat_rational_constant.hpp>

namespace scream {

/*
 * Raises a field X to a constant power p, elementwise.
 *
 * Parameters:
 *  - field_name: the input field X (Real data type, any layout)
 *  - exponent:   p, as a string: an integer ('2', '-1'), a fraction 'n/d' of two
 *                integers ('1/3'), or a decimal number ('0.5', '1e-3'). It cannot be 0.
 *                If it is none of those, it is the name of a constant: a physical constant
 *                (see BinaryOp), or a rank-0 field made of constants alone, like the one an
 *                expression such as Rair/Cpair makes (it is then an input of the diagnostic).
 *                A constant must be dimensionless and unscaled. It acts as a decimal: its
 *                value is not a fraction (unless it is an integer), so the units rule below
 *                applies.
 *  - invalid:    what an entry outside the domain of X^p becomes:
 *                  nan   (default) whatever the math library returns (NaN or
 *                        inf). With floating point exceptions enabled, this
 *                        traps: use it when X is not expected to be invalid.
 *                  mask  the entry is masked out (and set to the fill value)
 *                The domain is X>0; X==0 if p>0; and X<0 if p is an integer (here, one
 *                that is at most INT_MAX in absolute value: a larger one overflows or
 *                underflows anyway).
 *
 * The output has units u^p, with u the units of X. A unit is raised to a rational
 * power, so if X is not dimensionless and unscaled, p must be an integer or a
 * fraction 'n/d' (not a decimal like 0.5, which we do not guess a fraction for).
 * Both are exact, with n and d up to INT_MAX. A dimensionless, unscaled X (like
 * kg/kg) has no units to raise, so any p works, and the output is unitless.
 *
 * The data is always computed with the exponent as written ('0.5', or n/d as a double).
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

  std::string m_field_name;
  std::string m_exponent_str;   // as written
  Real        m_exponent = 0;

  // The exponent as a fraction, if it is an integer (up to INT_MAX) or was written as n/d.
  // It is in lowest terms, so p is an integer if its den is 1. Since p=0 is not a valid
  // exponent, 0 means that there is no fraction (a decimal that is not an integer).
  ekat::RationalConstant m_rat_exp = ekat::RationalConstant::zero();

  bool        m_mask_invalid = false;
  bool        m_out_masked   = false;
};

} // namespace scream

#endif // EAMXX_FIELD_POW_DIAG_HPP
