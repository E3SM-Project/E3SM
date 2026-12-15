#ifndef EAMXX_QUANTITY_HPP
#define EAMXX_QUANTITY_HPP

#include <ekat_math_utils.hpp>
#include <ekat_units.hpp>

#include <optional>

namespace scream {

// A value, with its units. A quantity with no units is a literal (e.g., 2): where units are
// combined (a product, a quotient), it acts as a pure number, i.e., as ekat::units::none.
template<typename Scalar>
struct Quantity
{
  using Units = ekat::units::Units;

  constexpr Quantity() : Quantity(ekat::invalid<Scalar>()) {}
  constexpr Quantity(const Scalar v, const std::optional<Units>& u = std::nullopt) : value(v), units(u) {}

  Scalar                 value;
  std::optional<Units>   units;  // empty for a literal
};

// Nano-util, that allows one to not having to bother to figure out the exact type
// of the scalar when creating a quantity object
template<typename S>
constexpr Quantity<S> create_quantity(const S s, const std::optional<ekat::units::Units>& u = std::nullopt)
{
  return Quantity<S>(s,u);
}

// ---------------- Operators overloads ------------------ //
// NOTE: a missing unit (a literal) acts as none, unless both are missing: the result is a literal too.
// A plain number is a literal, so the other overloads defer to the ones on two quantities.

template<typename S1, typename S2>
constexpr auto operator* (const Quantity<S1>& l, const Quantity<S2>& r)
{
  if (not l.units.has_value() and not r.units.has_value()) {
    return create_quantity(l.value*r.value);
  }
  const auto ul = l.units.has_value() ? *l.units : ekat::units::none;
  const auto ur = r.units.has_value() ? *r.units : ekat::units::none;
  return create_quantity(l.value*r.value,ul*ur);
}
template<typename S1, typename S2>
constexpr auto operator/ (const Quantity<S1>& l, const Quantity<S2>& r)
{
  if (not l.units.has_value() and not r.units.has_value()) {
    return create_quantity(l.value/r.value);
  }
  const auto ul = l.units.has_value() ? *l.units : ekat::units::none;
  const auto ur = r.units.has_value() ? *r.units : ekat::units::none;
  return create_quantity(l.value/r.value,ul/ur);
}
template<typename S1, typename S2>
constexpr auto operator* (const S1& l, const Quantity<S2>& r)
{
  return Quantity<S1>(l)*r;
}
template<typename S1, typename S2>
constexpr auto operator* (const Quantity<S1>& l, const S2 r)
{
  return l*Quantity<S2>(r);
}
template<typename S1, typename S2>
constexpr auto operator/ (const S1 l, const Quantity<S2>& r)
{
  return Quantity<S1>(l)/r;
}
template<typename S1, typename S2>
constexpr auto operator/ (const Quantity<S1>& l, const S2 r)
{
  return l/Quantity<S2>(r);
}

} // namespace scream

#endif // EAMXX_QUANTITY_HPP
