#include "vert_contract.hpp"

#include "share/physics/physics_constants.hpp"
#include "share/field/field_utils.hpp"
#include "share/physics/eamxx_common_physics_functions.hpp"
#include "share/physics/eamxx_water_loading.hpp"
#include "share/util/eamxx_universal_constants.hpp"

#include <ekat_team_policy_utils.hpp>
#include <ekat_std_utils.hpp>

namespace scream {

VertContract::
VertContract(const ekat::Comm &comm,
             const ekat::ParameterList &params,
             const std::shared_ptr<const AbstractGrid> &grid)
 : AbstractDiagnostic(comm, params, grid)
{
  m_field_name = m_params.get<std::string>("field_name");

  m_field_in_names.push_back(m_field_name);

  // we support either sum or avg
  m_contract_method = m_params.get<std::string>("contract_method");
  EKAT_REQUIRE_MSG(
      m_contract_method == "avg" || m_contract_method == "sum",
      "Error! VertContract only supports 'avg' or 'sum' as contract_method.\n"
      " - contract_method: " + m_contract_method + "\n");
  // we support either dp or dz weighting, or no weighting at all (none)
  m_weighting_method = m_params.get<std::string>("weighting_method", "none");
  EKAT_REQUIRE_MSG(
      m_weighting_method == "dp" || m_weighting_method == "dz" || m_weighting_method == "none",
      "Error! VertContract only supports 'dp' or 'dz' or 'none' as weighting_method.\n"
      " - weighting_method: " + m_weighting_method + "\n");

  // A weight field, as in X.sum('lev',weights=W). It replaces weighting_method.
  m_weight_name = m_params.get<std::string>("weight_name", "");
  if (not m_weight_name.empty()) {
    EKAT_REQUIRE_MSG(m_weighting_method == "none",
        "Error! VertContract takes either weighting_method or weight_name, not both.\n"
        " - weighting_method: " + m_weighting_method + "\n"
        " - weight_name     : " + m_weight_name + "\n");
    // X weighted by itself is allowed; the field is then an input once
    if (m_weight_name != m_field_name) {
      m_field_in_names.push_back(m_weight_name);
    }
  }

  if (m_weighting_method == "dp") {
    m_field_in_names.push_back("pseudo_density");
  } else if (m_weighting_method == "dz") {
    m_field_in_names.push_back("pseudo_density");
    m_field_in_names.push_back("qv");
    m_q_cond_names = get_water_loading_condensates();
    for (const auto& n : m_q_cond_names) {
      if (not ekat::contains(m_field_in_names,n)) {
        m_field_in_names.push_back(n);
      }
    }
    m_field_in_names.push_back("p_mid");
    m_field_in_names.push_back("T_mid");
  }
}

void VertContract::initialize_impl()
{
  using namespace ShortFieldTagsNames;
  using namespace ekat::units;

  const auto &f      = m_fields_in.at(m_field_name);
  const auto &fid    = f.get_header().get_identifier();
  const auto &layout = fid.get_layout();
  const auto vtag    = layout.tags().back();

  // if dp or dz, gotta give us ncol,nlev as inputs (so rank>=2)
  // else, can give us just nlev
  auto min_rank = (m_weighting_method == "none") ? 1 : 2;
  EKAT_REQUIRE_MSG(layout.rank() >= min_rank && layout.rank() <= 3,
                   "Error! Field rank not supported by VertContract.\n"
                   "For dp- and dz-weighted contractions, need at rank-2 fields.\n"
                   " - field name: " + fid.name() + "\n"
                   " - field layout: " + layout.to_string() + "\n");
  EKAT_REQUIRE_MSG(layout.tags().back() == LEV,
                   "Error! VertContract diagnostic expects a layout ending "
                   "with the 'LEV' tag.\n"
                   " - field name  : " + fid.name() + "\n"
                   " - field layout: " + layout.to_string() + "\n");

  auto diag_units = fid.get_units();

  auto w_units = none;
  const bool by_field = not m_weight_name.empty();
  // set up the weighting field
  if (by_field) {
    const auto& w   = m_fields_in.at(m_weight_name);
    const auto& wid = w.get_header().get_identifier();
    const auto& wl  = wid.get_layout();
    EKAT_REQUIRE_MSG(not w.has_valid_mask(),
        "Error! VertContract cannot use a masked field as weight.\n"
        "  As in xarray, weights cannot be missing; mask the weighted field instead.\n"
        " - field name : " + fid.name() + "\n"
        " - weight name: " + wid.name() + "\n");
    EKAT_REQUIRE_MSG((wl.rank()==1 and wl.tags().back()==LEV and wl.dim(0)==layout.dim(vtag)) or
                     wl.congruent(layout.clone().strip_dim(CMP,false)),
        "Error! VertContract weight must be (lev) or the field's layout without its components.\n"
        " - field name   : " + fid.name() + "\n"
        " - field layout : " + layout.to_string() + "\n"
        " - weight name  : " + wid.name() + "\n"
        " - weight layout: " + wl.to_string() + "\n");
    EKAT_REQUIRE_MSG(w.data_type() == f.data_type(),
        "Error! VertContract weight and field must have the same data type.\n"
        " - field name : " + fid.name() + "\n"
        " - weight name: " + wid.name() + "\n");
    // Read in place: the weight is another field, updated before this diag runs
    m_weight = w;
    w_units = wid.get_units();
  } else if (m_weighting_method == "dp") {
    m_weight = m_fields_in.at("pseudo_density").clone("vert_contract_wts", CloneFlags::CopyData);
    constexpr auto g_units = physics::Constants<Real>::gravit.units;
    w_units = m_weight.get_header().get_identifier().get_units() / g_units;
  } else if (m_weighting_method == "dz") {
    // TODO: for some reason the dz field keeps getting set to 0
    // TODO: as a workaround, just calculate dz here (sigh...)
    m_weight = m_fields_in.at("pseudo_density").clone("vert_contract_wts");
    w_units = m;
  } else {
    // no weighting needed, so we set it to 1 with layout of (lev)
    FieldLayout layout_wts = {{vtag}, {layout.dim(vtag)}};
    FieldIdentifier w_fid("vert_contract_wts", layout_wts, w_units, fid.get_grid_name());
    m_weight = Field(w_fid,true);
    m_weight.deep_copy(1);
  }

  diag_units = diag_units * w_units;
  if (m_contract_method == "avg") {
    diag_units = diag_units / w_units;
  }

  auto diag_name = m_field_name + "_vert_" + m_contract_method;
  if (by_field)
    diag_name += "_weighted_by_" + m_weight_name;
  else if (m_weighting_method != "none")
    diag_name += "_" + m_weighting_method + "_weighted";

  auto d_fid = fid.clone(diag_name).reset_layout(layout.clone().strip_dim(LEV)).reset_units(diag_units);
  add_output(d_fid);

  // A masked input needs the contracted weight for both methods: avg divides by it,
  // sum uses it to mask columns with no valid level. Except a sum weighted by a
  // field, which follows xarray: a column with no valid level sums to 0.
  const bool masked = f.has_valid_mask();
  if (m_contract_method == "avg" or (masked and not by_field)) {
    // m_weight_sum must have the same layout as d (f's layout without vtag)
    // so that scale_inv(m_weight_sum) is valid regardless of input rank.
    auto wsum_fid = fid.clone("weight_sum")
                       .reset_layout(layout.clone().strip_dim(vtag))
                       .reset_units(w_units);
    m_weight_sum = Field(wsum_fid,true);

    // m_ones is a ones-field with f's layout (not m_weight's layout).
    // Using f's layout ensures vert_contraction(m_weight_sum, m_ones, m_weight)
    // produces the correct (COL[xCMP]) denominator for any input rank.
    m_ones = f.clone("ones");
    m_ones.deep_copy(1);
    if (masked) {
      // Share the valid_mask so the denominator honours the same masking
      m_ones.set_valid_mask(f.get_valid_mask());
    }
    // Output gets a valid_mask, 1 where the denominator is nonzero: with a masked
    // input, where at least one level was valid; with a weight field, also where
    // the weights do not all vanish (xarray's mean is NaN there)
    if (masked or by_field) {
      get().create_valid_mask(Field::MaskInit::None);
    }
  }
}

void VertContract::compute_impl()
{
  const auto &f = m_fields_in.at(m_field_name);
  auto d = get();

  // Update the weights; if weighting by dp, we need to scale by 1/g
  if (m_weighting_method == "dp") {
    auto g = scream::physics::Constants<Real>::gravit.value;
    m_weight.update(m_fields_in.at("pseudo_density"), 1 / g, sp(0.0));
  } else if (m_weighting_method == "dz") {
    // TODO: for some reason the dz field keeps getting set to 0
    // TODO: as a workaround, just calculate dz here (sigh...)
    // m_weight.update(get_field_in("dz"), 1.0, 0.0);
    using KT          = KokkosTypes<DefaultDevice>;
    using MT          = typename KT::MemberType;
    using TPF         = ekat::TeamPolicyFactory<typename KT::ExeSpace>;
    using PF          = scream::PhysicsFunctions<DefaultDevice>;
    const int ncols   = m_weight.get_header().get_identifier().get_layout().dim(0);
    const int nlevs   = m_weight.get_header().get_identifier().get_layout().dim(1);
    const auto policy = TPF::get_default_team_policy(ncols, nlevs);

    auto dz_v = m_weight.get_view<Real **>();
    auto dp_v = m_fields_in.at("pseudo_density").get_view<const Real **>();
    compute_q_dry(m_q_dry,m_q_cond_names,[&](const std::string& n) { return m_fields_in.at(n); });
    auto q_dry_v = m_q_dry.get_view<const Real **>();
    auto pm_v = m_fields_in.at("p_mid").get_view<const Real **>();
    auto tm_v = m_fields_in.at("T_mid").get_view<const Real **>();
    auto qv_v = m_fields_in.at("qv").get_view<const Real **>();
    Kokkos::parallel_for(
        "Compute dz for " + get().name(), policy, KOKKOS_LAMBDA(const MT &team) {
          const int icol = team.league_rank();
          auto dz_icol   = ekat::subview(dz_v, icol);
          auto dp_icol   = ekat::subview(dp_v, icol);
          auto q_dry_icol = ekat::subview(q_dry_v, icol);
          auto pm_icol   = ekat::subview(pm_v, icol);
          auto tm_icol   = ekat::subview(tm_v, icol);
          auto qv_icol   = ekat::subview(qv_v, icol);
          // R* uses q_dry = 1 - qv - q_cond and qv (see eamxx_water_loading.hpp)
          PF::calculate_dz(team, dp_icol, pm_icol, tm_icol, q_dry_icol, qv_icol, dz_icol);
        });
  }

  // Now do the contraction itself
  vert_contraction(d, f, m_weight);

  if (m_weight_sum.is_allocated()) {
    // Denominator: sum_lev(weight * 1 * mask); layout matches d
    vert_contraction(m_weight_sum, m_ones, m_weight);
    if (d.has_valid_mask()) {
      // Mark where denominator is nonzero, then divide (avg only, and only where valid)
      auto& valid_out = d.get_valid_mask();
      compute_mask(m_weight_sum, 0, Comparison::NE, valid_out);
      if (m_contract_method == "avg") {
        d.scale_inv(m_weight_sum, valid_out);
      }
    } else {
      d.scale_inv(m_weight_sum);
    }
  }
}

} // namespace scream

