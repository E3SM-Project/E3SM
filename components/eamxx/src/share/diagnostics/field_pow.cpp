#include "share/diagnostics/field_pow.hpp"

#include "share/physics/physics_constants.hpp"
#include "share/field/field_pfor.hpp"

#include <ekat_string_utils.hpp>
#include <ekat_units.hpp>

#include <charconv>
#include <cmath>
#include <limits>
#include <optional>

namespace scream {

namespace {

// What the kernels need to know about the exponent
struct PowSpec {
  Real p;
  bool p_is_int;
};

// Whether x^p is defined. 0^0 is not, but p=0 is rejected on construction.
KOKKOS_INLINE_FUNCTION
bool in_domain (const PowSpec& s, const Real x) {
  return x>0 or (x==0 and s.p>0) or (x<0 and s.p_is_int);
}

KOKKOS_INLINE_FUNCTION
Real apply (const PowSpec& s, const Real x) {
  return Kokkos::pow(x,s.p);
}

// NOTE: kernels that go through field_pfor must be functors with a templated
//       operator() (not generic lambdas), since extended lambdas cannot be generic.

// Output not masked: compute everywhere, so an invalid x gives NaN (or inf)
struct PowKernel {
  PowSpec spec;

  template<typename YView, typename XView, typename... Idx>
  KOKKOS_INLINE_FUNCTION
  void operator() (const YView& y, const XView& x, const Idx&... i) const {
    y(i...) = apply(spec,x(i...));
  }
};

// Output mask (for invalid=mask) from the domain alone, for an unmasked x.
// NOTE: only compares x with 0, so it is safe where x holds a fill value
struct DomainMaskKernel {
  PowSpec spec;

  template<typename MaskView, typename XView, typename... Idx>
  KOKKOS_INLINE_FUNCTION
  void operator() (const MaskView& mask, const XView& x, const Idx&... i) const {
    mask(i...) = in_domain(spec,x(i...)) ? 1 : 0;
  }
};

// Same, for a masked x: the output mask is the input one, minus the entries out of domain
struct DomainMaskAndKernel {
  PowSpec spec;

  template<typename MaskView, typename InMaskView, typename XView, typename... Idx>
  KOKKOS_INLINE_FUNCTION
  void operator() (const MaskView& mask, const InMaskView& in_mask, const XView& x, const Idx&... i) const {
    mask(i...) = (in_mask(i...)!=0 and in_domain(spec,x(i...))) ? 1 : 0;
  }
};

// Output masked: compute only where the mask is set, and set the fill value
// elsewhere (until IO relies on valid_mask fields alone)
struct MaskedPowKernel {
  PowSpec spec;
  Real    fill_value;

  template<typename YView, typename MaskView, typename XView, typename... Idx>
  KOKKOS_INLINE_FUNCTION
  void operator() (const YView& y, const MaskView& mask, const XView& x, const Idx&... i) const {
    y(i...) = mask(i...)!=0 ? apply(spec,x(i...)) : fill_value;
  }
};

// Parses all of s as a number of type T (int or floating point).
// NOTE: from_chars rather than strto*/sto*: it does not depend on the locale, it
//       does not skip whitespace or take a '+', and it reports an out-of-range
//       value, where strtoll saturates (which would silently be another exponent).
//       dexpr already needs its floating point overload, to read literals.
template<typename T>
bool str2num (const std::string& s, T& value)
{
  const char* first = s.data();
  const char* last  = first + s.size();
  const auto [ptr,ec] = std::from_chars(first,last,value);
  return ec==std::errc{} and ptr==last;
}

// The numerator and denominator of an exponent 'n/d' must fit an int: ekat's rational
// constants multiply them, and print them, as such.
constexpr long long max_int = std::numeric_limits<int>::max();

// Whether all of s is a number, even one that a double cannot hold (e.g., 1e400)
bool is_number (const std::string& s)
{
  double v;
  const char* last = s.data() + s.size();
  const auto [ptr,ec] = std::from_chars(s.data(),last,v);
  return (ec==std::errc{} or ec==std::errc::result_out_of_range) and ptr==last;
}

// Parses s as an exponent: a fraction 'n/d' (exact, with a positive d), or a finite number.
// For a fraction, it also sets 'rat'. Returns false if s is neither, so it must name a constant.
// NOTE: if s is made of numbers (e.g., 1/0, 1e400, nan), we know what it is: it throws.
bool parse_exponent (const std::string& s, double& p, ekat::RationalConstant& rat)
{
  const auto parts = ekat::split(s,'/');
  if (parts.size()==2 and is_number(parts[0]) and is_number(parts[1])) {
    long long num, den;
    EKAT_REQUIRE_MSG (str2num(parts[0],num) and str2num(parts[1],den) and
                      den>0 and den<=max_int and num>=-max_int and num<=max_int,
        "Error! FieldPow's 'exponent' must be a fraction of two integers (with a positive denominator), or a number.\n"
        " - input: '" + s + "'\n"
        " - numerator and denominator are limited to " + std::to_string(max_int) + "\n");
    p   = static_cast<double>(num)/static_cast<double>(den);
    rat = ekat::RationalConstant(num,den);
    return true;
  }
  if (parts.size()==1 and is_number(s)) {
    EKAT_REQUIRE_MSG (str2num(s,p) and std::isfinite(p),
        "Error! FieldPow's 'exponent' must be a fraction of two integers or a finite number.\n"
        " - input: '" + s + "'\n");
    return true;
  }
  return false;
}

// A named physical constant (whatever its units are), not a numeric literal (which parse_constant
// takes too): a number is only an exponent if parse_exponent reads it
std::optional<Quantity<Real>> named_constant (const std::string& s)
{
  const auto& dict = physics::Constants<Real>::dictionary();
  const auto it = dict.find(s);
  if (it==dict.end()) {
    return std::nullopt;
  }
  return it->second;
}

} // anonymous namespace

FieldPow::
FieldPow (const ekat::Comm &comm,
          const ekat::ParameterList &params,
          const std::shared_ptr<const AbstractGrid>& grid)
 : AbstractDiagnostic(comm, params, grid)
{
  EKAT_REQUIRE_MSG (m_params.isParameter("field_name"),
      "Error! FieldPow requires 'field_name' in its input parameters.\n");
  EKAT_REQUIRE_MSG (m_params.isParameter("exponent"),
      "Error! FieldPow requires 'exponent' in its input parameters.\n");

  m_field_name   = m_params.get<std::string>("field_name");
  m_exponent_str = m_params.get<std::string>("exponent");
  m_field_in_names.push_back(m_field_name);

  // NOTE: the exponent is set in initialize_impl. Here we only need to know the inputs.
  // The exponent is a number or a fraction, or a named physical constant: none needs an input.
  // Anything else is assumed to name a field made of constants alone, like the one an expression
  // such as Rair/Cpair makes (see BinaryOp). If it is not, initialize_impl will complain.
  double p;
  auto rat = ekat::RationalConstant::zero();
  if (not parse_exponent(m_exponent_str,p,rat) and not named_constant(m_exponent_str)) {
    m_field_in_names.push_back(m_exponent_str);
  }

  const auto invalid = m_params.get<std::string>("invalid","nan");
  EKAT_REQUIRE_MSG (invalid=="nan" or invalid=="mask",
      "Error! Invalid value for FieldPow's 'invalid'.\n"
      " - input: '" + invalid + "'\n"
      " - valid values: 'nan', 'mask'\n");
  m_mask_invalid = invalid=="mask";
}

void FieldPow::initialize_impl()
{
  using namespace ekat::units;

  // The exponent, in double (see below), and what we know about it:
  // - a number (an integer, or a decimal), or a fraction 'n/d' (exact)
  // - else a constant: a named physical constant, or a field of constants (see BinaryOp).
  //   It must be dimensionless and unscaled, and it acts as a decimal
  double p;
  if (not parse_exponent(m_exponent_str,p,m_rat_exp)) {
    Quantity<Real> q;
    if (m_fields_in.count(m_exponent_str)==1) {
      const auto& f = m_fields_in.at(m_exponent_str);
      EKAT_REQUIRE_MSG (f.get_header().is_constant() and f.rank()==0,
          "Error! FieldPow's exponent must be a number, a fraction of two integers, or a constant\n"
          "(a physical constant, or an expression of them).\n"
          " - exponent: " + m_exponent_str + "\n");
      // The value is in the data (final once allocated), the units in the identifier
      const auto u = f.get_header().get_identifier().get_units();
      q = Quantity<Real>(f.get_view<const Real,Host>()(),
                         u==Units::invalid() ? std::nullopt : std::optional(u));
    } else {
      const auto c = named_constant(m_exponent_str);
      EKAT_REQUIRE_MSG (c.has_value(),
          "Error! FieldPow's exponent must be a number, a fraction of two integers, or a constant\n"
          "(a physical constant, or an expression of them), but it is none of those, and\n"
          "it is not an input field either.\n"
          " - exponent: " + m_exponent_str + "\n");
      q = *c;
    }
    EKAT_REQUIRE_MSG (not q.units.has_value() or *q.units==none,
        "Error! FieldPow's exponent must be dimensionless and unscaled.\n"
        " - exponent: " + m_exponent_str + "\n"
        " - exponent units: " + q.units->to_string() + "\n");
    p = static_cast<double>(q.value);
    EKAT_REQUIRE_MSG (std::isfinite(p),
        "Error! FieldPow's exponent must be finite.\n"
        " - exponent: " + m_exponent_str + "\n");
  }

  // NOTE: everything about the exponent (zero, integer, the fraction for the units) is decided
  //       in double, so that narrowing to Real (which can round 2+2^-24 to 2, in single
  //       precision) changes none of it.
  // An integer is also an exact fraction, for the units
  if (m_rat_exp.num==0 and p==std::round(p) and std::abs(p)<=static_cast<double>(max_int)) {
    m_rat_exp = ekat::RationalConstant(static_cast<long long>(p));
  }
  m_exponent = static_cast<Real>(p);
  EKAT_REQUIRE_MSG (m_exponent!=0,
      "Error! FieldPow's 'exponent' cannot be 0 (or so small that it is, as a Real): "
      "x^0 is 1, and 0^0 is not defined.\n"
      " - exponent: " + m_exponent_str + "\n");

  const auto& f   = m_fields_in.at(m_field_name);
  const auto& fid = f.get_header().get_identifier();

  EKAT_REQUIRE_MSG (f.data_type()==DataType::RealType,
      "Error! FieldPow only supports Real data type fields.\n"
      " - field name: " + fid.name() + "\n"
      " - field data type: " + e2str(f.data_type()) + "\n");

  // A field made of numeric literals alone (e.g., 2+3) has invalid units (see BinaryOp): it is a
  // pure number
  const auto u = fid.get_units()==Units::invalid() ? none : fid.get_units();
  Units diag_units = none;
  // Dimensionless and unscaled (e.g., kg/kg) stays so, for any exponent
  if (u!=none) {
    EKAT_REQUIRE_MSG (m_rat_exp.num!=0,
        "Error! FieldPow: the units of X^p are u^p, which needs p to be an integer or a fraction n/d.\n"
        " - field name: " + fid.name() + "\n"
        " - field units: " + u.to_string() + "\n"
        " - exponent: " + m_exponent_str + "\n"
        " - write the exponent as a fraction (e.g., 1/2 for 0.5), or make X dimensionless first (e.g., p/P0).\n");
    diag_units = pow(u,m_rat_exp);
  }

  // Name it after the exponent in lowest terms, if we have one (no '/' in a name), so that
  // equivalent spellings (2/6, 1/3) agree. Else, as written (e.g., 0.2857)
  std::string exp_name = m_exponent_str;
  if (m_rat_exp.num!=0) {
    exp_name = std::to_string(m_rat_exp.num);
    if (m_rat_exp.den!=1) {
      exp_name += "_over_" + std::to_string(m_rat_exp.den);
    }
  }

  auto& diag = add_output(FieldIdentifier(m_field_name + "_raised_to_" + exp_name,
                                          fid.get_layout().clone(), diag_units,
                                          fid.get_grid_name()));

  m_out_masked = f.has_valid_mask() or m_mask_invalid;
  if (m_mask_invalid) {
    diag.create_valid_mask();
  } else if (f.has_valid_mask()) {
    // The output is invalid exactly where the input is
    diag.set_valid_mask(f.get_valid_mask());
  }
}

void FieldPow::compute_impl()
{
  using details::field_pfor;
  using details::view_as;

  const auto& f = m_fields_in.at(m_field_name);
  const auto  d = get();

  const PowSpec spec{m_exponent,m_rat_exp.num!=0 and m_rat_exp.den==1};

  if (not m_out_masked) {
    field_pfor(PowKernel{spec},
               view_as<Real>(d), view_as<const Real>(f));
  } else {
    const auto& mask = d.get_valid_mask();
    if (m_mask_invalid) {
      if (f.has_valid_mask()) {
        field_pfor(DomainMaskAndKernel{spec},
                   view_as<int>(mask), view_as<const int>(f.get_valid_mask()),
                   view_as<const Real>(f));
      } else {
        field_pfor(DomainMaskKernel{spec},
                   view_as<int>(mask), view_as<const Real>(f));
      }
    }
    // Kernels on the same execution space run in order: no fence needed between them
    field_pfor(MaskedPowKernel{spec,constants::fill_value<Real>},
               view_as<Real>(d), view_as<const int>(mask), view_as<const Real>(f));
  }

  // field_pfor is asynchronous, but compute_impl must be blocking
  Kokkos::fence();
}

} // namespace scream
