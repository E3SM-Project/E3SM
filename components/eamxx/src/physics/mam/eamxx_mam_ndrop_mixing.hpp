#ifndef EAMXX_MAM_NDROP_MIXING_HPP
#define EAMXX_MAM_NDROP_MIXING_HPP

#include <ekat_parameter_list.hpp>
#include <mam4xx/ndrop.hpp>

namespace scream {
namespace detail {

inline mam4::ndrop::MixingOptions ndrop_mixing_options(ekat::ParameterList &params) {
  using mam4::ndrop::ImplicitSubstepPolicy;
  using mam4::ndrop::MixingIntegrator;
  const auto integrator = params.get<std::string>(
      "aero_vertical_mix_integrator", "forward_euler");
  const auto substeps = params.get<std::string>(
      "aero_vertical_mix_implicit_substeps", "controller");
  EKAT_REQUIRE_MSG(integrator == "forward_euler" || integrator == "imex" ||
                       integrator == "backward_euler",
                   "ERROR: mam_aci aero_vertical_mix_integrator must be "
                   "forward_euler, imex, or backward_euler (got '" +
                       integrator + "').");
  EKAT_REQUIRE_MSG(substeps == "controller" || substeps == "single",
                   "ERROR: mam_aci aero_vertical_mix_implicit_substeps must "
                   "be controller or single (got '" +
                       substeps + "').");
  EKAT_REQUIRE_MSG(!(integrator == "forward_euler" && substeps == "single"),
                   "ERROR: mam_aci aero_vertical_mix_implicit_substeps = "
                   "single requires an implicit integrator (imex or "
                   "backward_euler); forward_euler is only stable with the "
                   "controller substep count.");
  const MixingIntegrator mix_integrator =
      integrator == "imex"             ? MixingIntegrator::IMEX
      : integrator == "backward_euler" ? MixingIntegrator::BackwardEuler
                                       : MixingIntegrator::ForwardEuler;
  const ImplicitSubstepPolicy mix_policy =
      substeps == "single" ? ImplicitSubstepPolicy::SingleStep
                           : ImplicitSubstepPolicy::ControllerCount;
  return mam4::ndrop::MixingOptions(mix_integrator, mix_policy);
}

// Per-column totals for one physics step, including all nested subcycles.
// A call can have multiple retries. Count it only once in the fallback
// fraction, and separately track calls that entered with negative inputs.
struct NdropMixingDiagnostics {
  static constexpr const char *names[] = {
      "ndrop_mixing_nsubmix_executed", "ndrop_mixing_fallback_count",
      "ndrop_mixing_material_negative_count", "ndrop_mixing_input_negative_count",
      "ndrop_mixing_calls", "ndrop_mixing_fallback_calls",
      "ndrop_mixing_negative_input_calls", "ndrop_mixing_clean_fallback_calls"};
  static constexpr int size = sizeof(names) / sizeof(names[0]);
  static constexpr int max_exact = 1 << 24; // exact also in single precision
  mam4::ndrop::View1D fields[size];

  // Called once per team, with exclusive access to this column.
  KOKKOS_INLINE_FUNCTION
  void accumulate(int col, bool reset, const mam4::ndrop::MixingStatus &s) const {
    const bool fallback = s.fallback_count > 0;
    const bool negative = s.input_negative_count > 0;
    const int increments[] = {
        s.nsubmix_executed, s.fallback_count, s.material_negative_count,
        s.input_negative_count, 1, fallback, negative, fallback && !negative};
    static_assert(sizeof(increments) / sizeof(increments[0]) == size);
    for (int i = 0; i < size; ++i) {
      const auto old = reset ? mam4::Real(0) : fields[i](col);
      EKAT_KERNEL_REQUIRE_MSG(
          increments[i] >= 0 && increments[i] <= max_exact &&
              old >= 0 && old <= max_exact - increments[i],
          "ndrop mixing counter exceeds exact output range");
      fields[i](col) = old + increments[i];
    }
  }
};

}  // namespace detail
}  // namespace scream

#endif
