#ifndef EAMXX_PHYSICS_CONSTANTS_HPP
#define EAMXX_PHYSICS_CONSTANTS_HPP

#include "share/util/eamxx_quantity.hpp"
#include "share/core/eamxx_types.hpp"

#include <ekat_string_utils.hpp>
#include <ekat_math_utils.hpp>
#include <ekat_units.hpp>

#include <cmath>
#include <cstdlib>
#include <optional>
#include <string>

// Numerical values come from the Physical Constants Dictionary
#include "pcd_const.h"

namespace scream {
namespace physics {

/*
 * Physical/math constants used in EAMxx.
 *
 * Note that a potential optimization could be to change the type of
 * Scalar constants that have integer values to int.
 */

template <typename Scalar>
struct Constants
{
  using quantity_t = Quantity<Scalar>;
  using ci_string  = ekat::CaseInsensitiveString;
  using Units = ekat::units::Units;

  // Some predefined units
  static constexpr auto m   = ekat::units::m;
  static constexpr auto s   = ekat::units::s;
  static constexpr auto mol = ekat::units::mol;
  static constexpr auto kg  = ekat::units::kg;
  static constexpr auto g   = ekat::units::g;
  static constexpr auto Pa  = ekat::units::Pa;
  static constexpr auto K   = ekat::units::K;
  static constexpr auto J   = ekat::units::J;
  static constexpr auto W   = ekat::units::W;

  // Some shorthand units
  static constexpr auto m2     = (m*m).rename("m2");
  static constexpr auto m3     = (m*m*m).rename("m3");
  static constexpr auto s2     = (s*s).rename("s2");

  // Commonly used numeric constants
  static constexpr Scalar ZERO    = 0.0;
  static constexpr Scalar ONE     = 1;
  static constexpr Scalar THIRD   = 1.0/3.0;
  static constexpr Scalar SXTH    = 1.0/6.0;
  static constexpr Scalar Pi      = pcd::pi;
  static constexpr Scalar PIOV3   = Pi*THIRD;
  static constexpr Scalar PIOV6   = Pi*SXTH;
  static constexpr Scalar macheps = std::numeric_limits<Real>::epsilon();

  // Physical constants
  static constexpr auto Cpair           = quantity_t(pcd::dry_air_specific_heat_capacity_reference, J/kg/K);
  static constexpr auto CP              = Cpair;          // heat constant of air at constant pressure, J/kg
  static constexpr auto INV_CP          = ONE/CP;
  static constexpr auto Rair            = quantity_t(pcd::dry_air_specific_gas_constant_reference, J/kg/K); // gas constant for dry air
  static constexpr auto RD              = Rair;
  static constexpr auto RH2O            = quantity_t(pcd::water_vapor_specific_gas_constant_reference, J/kg/K); // Water vapor gas constant
  static constexpr auto RV              = RH2O;

  static constexpr auto RHO_H2O         = quantity_t(pcd::pure_water_density_reference,kg/m3);
  static constexpr auto INV_RHO_H2O     = 1/RHO_H2O;
  static constexpr auto RHOW            = RHO_H2O;
  static constexpr auto INV_RHOW        = 1/RHOW;
  static constexpr auto RhoIce          = quantity_t(pcd::sea_ice_density_reference,kg/m3);     // Ice density at 0 C from Wallace+Hobbes 1977

  static constexpr auto MWH2O           = quantity_t(1000*pcd::water_vapor_molar_mass_reference, g/mol);   // water molar mass
  static constexpr auto MWWV            = MWH2O;
  static constexpr auto MWdry           = quantity_t(1000*pcd::dry_air_molar_mass_reference, g/mol);   // dry air molar mass
  static constexpr auto ep_2            = MWH2O / MWdry;               // dimensionless (MWH2O/MWdry)
  static constexpr auto o2mmr           = quantity_t(0.23143,ekat::units::none);  // o2 mass mixing ratio (dimensionless)

  static constexpr auto gravit          = quantity_t(pcd::standard_acceleration_of_gravity, m/s2);

  static constexpr auto LatVap          = quantity_t(pcd::latent_heat_of_vaporization_reference, J/kg);
  static constexpr auto LatIce          = quantity_t(pcd::latent_heat_of_fusion_reference, J/kg);
  static constexpr auto CpLiq           = quantity_t(pcd::pure_water_specific_heat_capacity_reference, J/kg/K);

  static constexpr auto Tmelt           = quantity_t(pcd::pure_water_freezing_temperature_reference, K);
  static constexpr auto T_zerodegc      = Tmelt;
  static constexpr auto T_homogfrz      = quantity_t(Tmelt.value - 40,K);
  static constexpr auto T_rainfrz       = quantity_t(Tmelt.value - 4,K);

  static constexpr Scalar RHO_RIMEMIN   =  50.0;  //Min limit for rime density [kg m-3]
  static constexpr Scalar RHO_RIMEMAX   = 900.0;  //Max limit for rime density [kg m-3]
  static constexpr Scalar INV_RHO_RIMEMAX  =  1.0/RHO_RIMEMAX; // Inverse for limits for rime density [kg m-3]
  static constexpr Scalar BIMM          = 2.0;
  static constexpr Scalar CONS1         = PIOV6*RHOW.value;
  static constexpr Scalar CONS2         = 4.*PIOV3*RHOW.value;
  static constexpr Scalar CONS3         =  1.0/(CONS2*1.562500000000000e-14); // 1./(CONS2*pow(25.e-6,3.0));
  static constexpr Scalar CONS5         = PIOV6*BIMM;
  static constexpr Scalar CONS6         = PIOV6*PIOV6*RHOW.value*BIMM;
  static constexpr Scalar CONS7         = 4.*PIOV3*RHOW.value*1.e-18;
  static constexpr Scalar QSMALL        = 1.e-14;
  static constexpr Scalar QTENDSMALL    = 1e-20;
  static constexpr Scalar BSMALL        = 1.e-15;
  static constexpr Scalar NSMALL        = 1.e-16;
  static constexpr auto P0              = quantity_t(100000.0,Pa);        // reference pressure, Pa
  static constexpr auto RHOSUR          = P0/(RD*Tmelt);
  static constexpr Scalar rhosui        = 60000/(RD.value*253.15);
  static constexpr auto RHO_1000MB      = P0/(RD*Tmelt);
  static constexpr Scalar RHO_600MB     = 60000/(RD.value*253.15);
  //  static constexpr Scalar Tol           = ekat::is_single_precision<Real>::value ? 2e-5 : 1e-14;
  static constexpr Scalar dt_left_tol   = 1.e-4;
  static constexpr Scalar bcn           = 2.;
  static constexpr Scalar dropmass      = 5.2e-7;
  static constexpr Scalar NCCNST        = 200.0e+6;
  static constexpr Scalar incloud_limit = 5.1e-3;
  static constexpr Scalar precip_limit  = 1.0e-2;
  static constexpr Scalar Karman        = 0.4;
  static constexpr auto Avogad          = quantity_t (pcd::avogadro_constant,1/mol);
  static constexpr auto Boltz           = quantity_t (pcd::boltzmann_constant,J/K);
  static constexpr auto Rgas            = Avogad * Boltz; // universal gas constant, J/mol/K
  static constexpr auto RWV             = quantity_t (pcd::water_vapor_specific_gas_constant_reference, J/kg/K);
  static constexpr Scalar ZVIR          = (RWV.value / Rair.value) - 1.0;
  static constexpr Scalar f1r           = 0.78;
  static constexpr Scalar f2r           = 0.32;
  static constexpr Scalar nmltratio     = 1.0; // ratio of rain number produced to ice number loss from melting
  static constexpr Scalar basetemp      = 300.0;
  static constexpr auto r_earth         = quantity_t(pcd::mean_radius,m); // Radius of the earth in m
  static constexpr auto stebol          = quantity_t(pcd::stefan_boltzmann_constant,W/m2/pow(K,4)); // Stefan-Boltzmann's constant (W/m^2/K^4)
  static constexpr auto omega           = quantity_t(pcd::angular_velocity,ekat::units::rad/s); // Earth's rotation (rad/sec)

  // Table dimension constants
  static constexpr int VTABLE_DIM0    = 300;
  static constexpr int VTABLE_DIM1    = 10;
  static constexpr int MU_R_TABLE_DIM = 150;

  // switch for warm-rain parameterization
  // = 1 Seifert and Beheng 2001
  // = 2 Beheng 1994
  // = 3 Khairoutdinov and Kogan 2000
  static constexpr int IPARAM         = 3;

  // Gases
  static Scalar get_gas_mol_weight(ci_string gas_name);

  // For use in converting area to length for a column cell
  // World Geodetic System 1984 (WGS84)
  static constexpr Scalar earth_ellipsoid1 = 111132.92; // first coefficient, meters per degree longitude at equator
  static constexpr Scalar earth_ellipsoid2 = 559.82;    // second expansion coefficient for WGS84 ellipsoid
  static constexpr Scalar earth_ellipsoid3 = 1.175;     // third expansion coefficient for WGS84 ellipsoid

  // Perturbation magnitude for derivative used for implicit stress, in Pa (move to namelist?)
  static constexpr Scalar tau_pert_mag = 0.001;

  static const std::map<ci_string,quantity_t>& dictionary() {
    static std::map<ci_string,quantity_t> dict;
    if (dict.size()==0) {
      dict["Cpair"]       = Cpair;
      dict["CP"]          = CP;
      dict["INV_CP"]      = INV_CP;
      dict["Rair"]        = Rair;
      dict["RH2O"]        = RH2O;
      dict["RV"]          = RV;
      dict["RD"]          = RD;
      dict["RHO_H2O"]     = RHO_H2O;
      dict["INV_RHO_H2O"] = INV_RHO_H2O;
      dict["RHOW"]        = RHOW;
      dict["INV_RHOW"]    = INV_RHOW;
      dict["RhoIce"]      = RhoIce;
      dict["MWH2O"]       = MWH2O;
      dict["MWWV"]        = MWWV;
      dict["MWdry"]       = MWdry;
      dict["ep_2"]        = ep_2;
      dict["o2mmr"]       = o2mmr;
      dict["gravit"]      = gravit;
      dict["LatVap"]      = LatVap;
      dict["LatIce"]      = LatIce;
      dict["CpLiq"]       = CpLiq;
      dict["Tmelt"]       = Tmelt;
      dict["T_zerodegc"]  = T_zerodegc;
      dict["T_homogfrz"]  = T_homogfrz;
      dict["T_rainfrz"]   = T_rainfrz;

      dict["P0"]          = P0;
      dict["RHOSUR"]      = RHOSUR;
      dict["Avogad"]      = Avogad;
      dict["Boltz"]       = Boltz;
      dict["Rgas"]        = Rgas;
      dict["RWV"]         = RWV;
      dict["r_earth"]     = r_earth;
      dict["stebol"]      = stebol;
      // NOTE: not "omega", which is also the name of a field (the vertical velocity)
      dict["omega_earth"] = omega;
    }
    return dict;
  }
};

// Gases
// Define the molecular weight for each gas, which can then be
// used to determine the volume mixing ratio for each gas.
template <typename Scalar>
Scalar Constants<Scalar>::get_gas_mol_weight(ci_string gas_name) {
  //TODO: Possible improvement would be to design a device friendly function
  if        (gas_name == "h2o") {
    return MWH2O.value;
  } else if (gas_name == "co2") {
    return 44.0095;
  } else if (gas_name == "o3" ) {
    return 47.9982;
  } else if (gas_name == "n2o") {
    return 44.0128;
  } else if (gas_name == "co" ) {
    return 28.0101;
  } else if (gas_name == "ch4") {
    return 16.04246;
  } else if (gas_name == "o2" ) {
    return 31.998;
  } else if (gas_name == "n2" ) {
    return 28.0134;
  } else if (gas_name == "cfc11" ) {
    return 136.;
  } else if (gas_name == "cfc12" ) {
    return 120.;
  }
  return ekat::invalid<Scalar>();
}

template <typename Scalar>
constexpr Scalar Constants<Scalar>::NSMALL;

template <typename Scalar>
constexpr Scalar Constants<Scalar>::QSMALL;

template <typename Scalar>
constexpr Scalar Constants<Scalar>::QTENDSMALL;

namespace detail {
// NOTE: strtod because from_chars for floating point is missing on some
//       compilers we support (e.g. compy).
template <typename Scalar>
bool str2scalar (const std::string& s, Scalar& value) {
  if (s.empty()) return false;

  char* endptr;
  const char* startptr = s.c_str();
  const double d = std::strtod(startptr,&endptr);

  if (endptr==startptr or *endptr!='\0') return false;
  // strtod also takes "nan"/"inf"; those are names (e.g., of fields) to us, not numbers.
  if (not std::isfinite(d)) return false;

  value = static_cast<Scalar>(d);
  return true;
}
} // namespace detail

// Parses s as a named physical constant (see Constants::dictionary), or as a numeric literal.
// A literal has no units of its own, so it gets invalid units. Returns nothing if s is neither
// (e.g., it is the name of a field). The dictionary is checked first: a lookup is cheaper than
// a strtod, and named constants are the common case.
template <typename Scalar>
std::optional<Quantity<Scalar>> parse_constant (const std::string& s)
{
  const auto& dict = Constants<Scalar>::dictionary();
  const auto it = dict.find(s);
  if (it!=dict.end()) {
    return it->second;
  }
  Scalar value;
  if (detail::str2scalar(s,value)) {
    return Quantity<Scalar>(value);
  }
  return std::nullopt;
}

} // namespace physics

} // namespace scream

#endif // EAMXX_PHYSICS_CONSTANTS_HPP
