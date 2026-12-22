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

// What the kernels need to know about the exponent: its value, and whether it is an integer
// (a negative base is in the domain of x^p only then)
struct PowSpec {
  explicit PowSpec (const Real p_) : p(p_), p_is_int(p_==std::round(p_)) {}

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

// a^x for a constant base a (positive, so there is no domain to check). x may hold a fill value
// only where it is masked: there, the output is not computed
struct PowBaseKernel {
  Real a;

  template<typename YView, typename XView, typename... Idx>
  KOKKOS_INLINE_FUNCTION
  void operator() (const YView& y, const XView& x, const Idx&... i) const {
    y(i...) = Kokkos::pow(a,x(i...));
  }
};

// The masked entries of the output are not computed, and are not to be read (the mask says so):
// they just get x, which is already there.
struct MaskedPowBaseKernel {
  Real a;

  template<typename YView, typename MaskView, typename XView, typename... Idx>
  KOKKOS_INLINE_FUNCTION
  void operator() (const YView& y, const MaskView& mask, const XView& x, const Idx&... i) const {
    y(i...) = mask(i...)!=0 ? Kokkos::pow(a,x(i...)) : x(i...);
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

// Parses s as a fraction 'n/d' of two integers (with a positive d), which is exact. It sets 'p'
// and 'rat' (the exact value, for the units), and returns true. Returns false if s is not made
// of two numbers.
// NOTE: if s is made of two numbers but is not such a fraction (e.g., 1/0, 0.5/2), we know what
//       it is: it throws.
bool parse_fraction (const std::string& s, Real& p, ekat::RationalConstant& rat)
{
  const auto parts = ekat::split(s,'/');
  if (parts.size()!=2 or not is_number(parts[0]) or not is_number(parts[1])) {
    return false;
  }
  long long num, den;
  EKAT_REQUIRE_MSG (str2num(parts[0],num) and str2num(parts[1],den) and
                    den>0 and den<=max_int and num>=-max_int and num<=max_int,
      "Error! FieldPow's 'exponent' must be a fraction of two integers (with a positive denominator), or a number.\n"
      " - input: '" + s + "'\n"
      " - numerator and denominator are limited to " + std::to_string(max_int) + "\n");
  p   = static_cast<Real>(num)/static_cast<Real>(den);
  rat = ekat::RationalConstant(num,den);
  return true;
}

// Parses s as a constant: a named physical constant, or a number (with invalid units, like in
// BinaryOp). Returns nothing if s is neither (e.g., it is the name of a field).
// NOTE: if s is made of a number we cannot hold (e.g., nan, 1e400, or 1e39 as a float), we know
//       what it is: it throws, rather than being taken for the name of a (missing) field.
std::optional<Quantity<Real>> parse_scalar (const std::string& s)
{
  auto q = physics::parse_constant<Real>(s);
  if (q.has_value() and not std::isfinite(q->value)) {
    q.reset();
  }
  EKAT_REQUIRE_MSG (q.has_value() or not is_number(s),
      "Error! FieldPow's 'base' and 'exponent' must be finite numbers (as a Real), if they are numbers.\n"
      " - input: '" + s + "'\n");
  return q;
}

} // anonymous namespace

FieldPow::
FieldPow (const ekat::Comm &comm,
          const ekat::ParameterList &params,
          const std::shared_ptr<const AbstractGrid>& grid)
 : AbstractDiagnostic(comm, params, grid)
{
  EKAT_REQUIRE_MSG (m_params.isParameter("base"),
      "Error! FieldPow requires 'base' in its input parameters.\n");
  EKAT_REQUIRE_MSG (m_params.isParameter("exponent"),
      "Error! FieldPow requires 'exponent' in its input parameters.\n");

  m_base_str     = m_params.get<std::string>("base");
  m_exponent_str = m_params.get<std::string>("exponent");

  // A number (or a fraction, for the exponent), or a named physical constant, is the base/exponent
  // already, and needs no input. Anything else is assumed to name a field: the one to raise, or to
  // raise to, or a field made of constants alone, like the one an expression such as Rair/Cpair
  // makes (see BinaryOp). The latter is only known in initialize_impl, which also complains if it
  // is neither.
  m_base_scalar = parse_scalar(m_base_str);
  if (not m_base_scalar) {
    m_field_in_names.push_back(m_base_str);
  }
  Real frac;
  auto rat = ekat::RationalConstant::zero();
  if (parse_fraction(m_exponent_str,frac,rat)) {
    m_exp_scalar = Quantity<Real>(frac);
  } else {
    m_exp_scalar = parse_scalar(m_exponent_str);
  }
  if (not m_exp_scalar) {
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

  // A field of constants (see BinaryOp) is a constant too. Its value is in the data (final once
  // allocated), and its units in the identifier
  auto constant_field = [&](const std::string& s) -> std::optional<Quantity<Real>> {
    if (m_fields_in.count(s)==1) {
      const auto& f = m_fields_in.at(s);
      if (f.get_header().is_constant() and f.rank()==0) {
        return Quantity<Real>(f.get_view<const Real,Host>()(),f.get_header().get_identifier().get_units());
      }
    }
    return std::nullopt;
  };
  if (not m_base_scalar) {
    m_base_scalar = constant_field(m_base_str);
  }
  if (not m_exp_scalar) {
    m_exp_scalar = constant_field(m_exponent_str);
  }
  const bool base_const = m_base_scalar.has_value();
  const bool exp_const  = m_exp_scalar.has_value();

  for (const auto& op : {std::make_pair(base_const,m_base_str),std::make_pair(exp_const,m_exponent_str)}) {
    EKAT_REQUIRE_MSG (op.first or m_fields_in.count(op.second)==1,
        "Error! FieldPow's 'base' and 'exponent' must be a number, a constant, or a field.\n"
        " - input: " + op.second + "\n");
  }
  EKAT_REQUIRE_MSG (base_const or exp_const,
      "Error! FieldPow cannot raise a field to a field (yet): one of them must be a constant.\n"
      " - base: " + m_base_str + "\n"
      " - exponent: " + m_exponent_str + "\n");

  // The exact exponent, for the units: a fraction n/d, or else an integer. A decimal that is not
  // an integer has none: 0 means so, since p=0 is not a valid exponent
  auto rat = ekat::RationalConstant::zero();
  Real frac;
  parse_fraction(m_exponent_str,frac,rat);

  // The exponent, if it is a constant, must be dimensionless and unscaled. Sets rat
  auto resolve_exponent = [&]() {
    // A constant exponent must be dimensionless and unscaled
    EKAT_REQUIRE_MSG (m_exp_scalar->units==Units::invalid() or m_exp_scalar->units==none,
        "Error! FieldPow's exponent must be dimensionless and unscaled.\n"
        " - exponent: " + m_exponent_str + "\n"
        " - exponent units: " + m_exp_scalar->units.to_string() + "\n");
    EKAT_REQUIRE_MSG (std::isfinite(m_exp_scalar->value),
        "Error! FieldPow's exponent must be finite.\n"
        " - exponent: " + m_exponent_str + "\n");

    // NOTE: everything about the exponent (zero, integer, the fraction for the units) is decided
    //       on the Real we compute with (in single precision, 2+2^-24 is 2, and so are its units)
    // An integer is also an exact fraction, for the units
    const Real p = m_exp_scalar->value;
    if (rat.num==0 and p==std::round(p) and std::abs(p)<=static_cast<Real>(max_int)) {
      rat = ekat::RationalConstant(static_cast<long long>(p));
    }
    EKAT_REQUIRE_MSG (p!=0,
        "Error! FieldPow's 'exponent' cannot be 0 (or so small that it is, as a Real): "
        "x^0 is 1, and 0^0 is not defined.\n"
        " - exponent: " + m_exponent_str + "\n");
  };

  if (base_const and exp_const) {
    // a^p: a constant too (a rank-0 field, like the ones BinaryOp makes), computed now
    resolve_exponent();
    const Real a = m_base_scalar->value;
    const Real p = m_exp_scalar->value;
    EKAT_REQUIRE_MSG (std::isfinite(a) and in_domain(PowSpec(p),a),
        "Error! FieldPow: the base is outside the domain of a^p (a>0; a==0 if p>0; a<0 if p is an integer).\n"
        " - base: " + m_base_str + "\n"
        " - exponent: " + m_exponent_str + "\n");
    // A literal alone (e.g., 2^3) stays a literal (see BinaryOp), and else the units are u^p
    Units diag_units = Units::invalid();
    if (m_base_scalar->units!=Units::invalid()) {
      diag_units = none;
      if (m_base_scalar->units!=none) {
        EKAT_REQUIRE_MSG (rat.num!=0,
            "Error! FieldPow: the units of a^p are u^p, which needs p to be an integer or a fraction n/d.\n"
            " - base: " + m_base_str + "\n"
            " - base units: " + m_base_scalar->units.to_string() + "\n"
            " - exponent: " + m_exponent_str + "\n");
        diag_units = pow(m_base_scalar->units,rat);
      }
    }
    const auto value = static_cast<Real>(std::pow(a,p));
    EKAT_REQUIRE_MSG (std::isfinite(value),
        "Error! FieldPow: a^p is not finite (as a Real).\n"
        " - base: " + m_base_str + "\n"
        " - exponent: " + m_exponent_str + "\n");
    auto& diag = add_output(FieldIdentifier(m_base_str + "_raised_to_" + m_exponent_str,
                                            FieldLayout({},{}), diag_units,
                                            m_params.get<std::string>("grid_name")));
    diag.deep_copy(value);
    diag.set_constant();
    return;
  }

  const std::string field_name = base_const ? m_exponent_str : m_base_str;
  const auto& f   = m_fields_in.at(field_name);
  const auto& fid = f.get_header().get_identifier();

  EKAT_REQUIRE_MSG (f.data_type()==DataType::RealType,
      "Error! FieldPow only supports Real data type fields.\n"
      " - field name: " + fid.name() + "\n"
      " - field data type: " + e2str(f.data_type()) + "\n");

  // A field made of numeric literals alone (e.g., 2+3) has invalid units (see BinaryOp): it is a
  // pure number
  const auto u = fid.get_units()==Units::invalid() ? none : fid.get_units();

  if (base_const) {
    // a^X: dimensionless, and the base is positive so that the result is always real
    EKAT_REQUIRE_MSG (m_base_scalar->units==Units::invalid() or m_base_scalar->units==none,
        "Error! FieldPow's base must be dimensionless and unscaled, to be raised to a field.\n"
        " - base: " + m_base_str + "\n"
        " - base units: " + m_base_scalar->units.to_string() + "\n");
    EKAT_REQUIRE_MSG (u==none,
        "Error! FieldPow's exponent must be dimensionless and unscaled, if it is a field.\n"
        " - field name: " + fid.name() + "\n"
        " - field units: " + u.to_string() + "\n");
    EKAT_REQUIRE_MSG (std::isfinite(m_base_scalar->value) and m_base_scalar->value>0,
        "Error! FieldPow's base must be positive, to be raised to a field.\n"
        " - base: " + m_base_str + "\n");
    EKAT_REQUIRE_MSG (not m_mask_invalid,
        "Error! FieldPow's 'invalid' does not apply to a constant raised to a field: nothing is outside the domain.\n");

    auto& diag = add_output(FieldIdentifier(m_base_str + "_raised_to_" + field_name,
                                            fid.get_layout().clone(), none,
                                            fid.get_grid_name()));
    m_out_masked = f.has_valid_mask();
    if (m_out_masked) {
      diag.set_valid_mask(f.get_valid_mask());
    }
    return;
  }

  resolve_exponent();

  Units diag_units = none;
  // Dimensionless and unscaled (e.g., kg/kg) stays so, for any exponent
  if (u!=none) {
    EKAT_REQUIRE_MSG (rat.num!=0,
        "Error! FieldPow: the units of X^p are u^p, which needs p to be an integer or a fraction n/d.\n"
        " - field name: " + fid.name() + "\n"
        " - field units: " + u.to_string() + "\n"
        " - exponent: " + m_exponent_str + "\n"
        " - write the exponent as a fraction (e.g., 1/2 for 0.5), or make X dimensionless first (e.g., p/P0).\n");
    diag_units = pow(u,rat);
  }

  auto& diag = add_output(FieldIdentifier(field_name + "_raised_to_" + m_exponent_str,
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

  const auto  d = get();
  if (d.get_header().is_constant()) {
    return; // A constant to a constant: computed once, on initialization
  }

  const auto& f = m_fields_in.at(m_base_scalar ? m_exponent_str : m_base_str);

  if (m_base_scalar) {
    if (not m_out_masked) {
      field_pfor(PowBaseKernel{m_base_scalar->value},
                 view_as<Real>(d), view_as<const Real>(f));
    } else {
      field_pfor(MaskedPowBaseKernel{m_base_scalar->value},
                 view_as<Real>(d), view_as<const int>(d.get_valid_mask()), view_as<const Real>(f));
    }
    Kokkos::fence();
    return;
  }

  const PowSpec spec(m_exp_scalar->value);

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
