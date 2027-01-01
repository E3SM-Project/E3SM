#ifndef EAMXX_WATER_LOADING_HPP
#define EAMXX_WATER_LOADING_HPP

#include "share/field/field.hpp"
#include "share/data_managers/field_request.hpp"

#include <list>
#include <string>
#include <vector>

namespace scream {

/*
 * Condensate water loading helpers.
 *
 * With water loading, pseudo_density is the total mass of dry air, vapor and the
 * condensates listed in water_loading_condensates. Outside the dycore, physics and
 * diagnostics use the dry-air mass fraction
 *
 *   q_dry = 1 - qv - q_cond,   q_cond = sum of the water loading condensates,
 *
 * so that R* = Rd*q_dry + Rv*qv, with no contribution from the condensates.
 * Without water loading the condensate list is empty and q_dry = 1 - qv.
 *
 * NOTE: physics does not update pseudo_density, so after a process changes qv or
 *       the condensates, pseudo_density is stale. q_dry above is the dry air
 *       fraction of that (stale) pseudo_density. This is a uniform approximation
 *       across physics and diagnostics until pseudo_density is updated after
 *       each parameterization. During physics, pseudo_density_dry/pseudo_density
 *       is the more accurate dry fraction; P3, MAM optics and wet scavenging, and
 *       the RH diagnostic still use pseudo_density_dry (see
 *       docs/developer/mixing_ratios.md).
 */

// The condensates included in the water loading, as set by the AD.
// Empty if water loading is off (the default).
// The AD sets the list in setup_water_loading (in create_grids), before any
// diagnostic is created. Diagnostics read it once, in create_requests, so one
// created before the AD sets it would get an empty list. Atmosphere processes do
// not read it: they get water_loading and the condensates from their parameters.
inline std::vector<std::string>& water_loading_condensates_impl () {
  static std::vector<std::string> names;
  return names;
}
inline void set_water_loading_condensates (const std::vector<std::string>& names) {
  water_loading_condensates_impl() = names;
}
inline const std::vector<std::string>& get_water_loading_condensates () {
  return water_loading_condensates_impl();
}

// Whether a field named 'name' is already in the list of field requests
inline bool is_field_requested (const std::list<FieldRequest>& requests,
                                const std::string& name) {
  for (const auto& r : requests) {
    if (r.fid.name()==name) return true;
  }
  return false;
}

// Compute q_dry = 1 - qv - sum(q_cond). If q_dry is not allocated, it is
// allocated with the same layout and packing as qv.
// The condensates are subtracted one at a time, ((1-qv)-qc)-qr)-qi, while HOMME's
// ElementOps::compute_q_dry forms (1-qv)-(qc+qr+qi). With water loading on the two
// can differ at roundoff for the same tracers; without it (no condensates) both are
// exactly 1-qv. Matching HOMME would need a scratch field for the condensate sum.
inline void compute_q_dry (Field& q_dry, const Field& qv, const std::vector<Field>& q_cond) {
  if (not q_dry.is_allocated()) {
    q_dry = qv.clone("q_dry", CloneFlags::MatchPacking);
  }
  q_dry.deep_copy(1);
  q_dry.update(qv,-1,1);
  for (const auto& q : q_cond) {
    q_dry.update(q,-1,1);
  }
}

// Same as above, with qv and the condensates retrieved by name via get_field
template<typename GetField>
void compute_q_dry (Field& q_dry, const std::vector<std::string>& q_cond_names,
                    GetField&& get_field) {
  std::vector<Field> q_cond;
  for (const auto& n : q_cond_names) {
    q_cond.push_back(get_field(n));
  }
  compute_q_dry(q_dry,get_field("qv"),q_cond);
}

} // namespace scream

#endif // EAMXX_WATER_LOADING_HPP
