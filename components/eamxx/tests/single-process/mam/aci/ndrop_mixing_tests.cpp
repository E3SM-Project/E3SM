#include <catch2/catch.hpp>
#include <physics/mam/eamxx_mam_ndrop_mixing.hpp>

#include <cstring>

namespace {
using namespace mam4::ndrop;
using mam4::Real;
using scream::detail::NdropMixingDiagnostics;
using scream::detail::ndrop_mixing_options;

MixingOptions options(const std::string &method, const std::string &policy) {
  ekat::ParameterList params;
  params.set("aero_vertical_mix_integrator", method);
  params.set("aero_vertical_mix_implicit_substeps", policy);
  return ndrop_mixing_options(params);
}

// Two equal, fully cloudy layers, zero activation and exchange rate 0.75/s.
// Over 1 s the controller takes two steps. The droplet difference is multiplied
// by 1 - 1.5*h for FE and 1/(1 + 1.5*h) for either implicit method.
Real mix(const MixingOptions opts, const int expected_steps) {
  constexpr int modes = mam4::AeroConfig::num_modes();
  constexpr int top = pver - 2;
  View1D one("one", pver), eddy("eddy", pver), drops("drops", pver);
  View1D op("op", pver), om("om", pver), kp("kp", pver), km("km", pver);
  View1D saved("saved", pver);
  View2D nact("nact", pver, modes), mact("mact", pver, modes);
  View3D inter("inter", pver, 2, ncnst_tot), cloud("cloud", pver, 2, ncnst_tot);
  Kokkos::deep_copy(one, Real(1));
  const auto ws = opts.integrator == MixingIntegrator::ForwardEuler
                      ? ImplicitWorkspace()
                      : ImplicitWorkspace::allocate("mixing_test");
  NdropMixingDiagnostics diag;
  for (auto &field : diag.fields)
    field = View1D("counter", 1);
  Kokkos::parallel_for(
      "ndrop_options", mam4::ThreadTeamPolicy(1, Kokkos::AUTO),
      KOKKOS_LAMBDA(const mam4::ThreadTeam &team) {
        Kokkos::single(Kokkos::PerTeam(team), [&]() {
          eddy(top) = Real(0.75);
          drops(top) = Real(1);
        });
        team.team_barrier();
        int old = 0, next = 1;
        MixingStatus status;
#ifdef MAM4XX_EVAL_DIAGNOSTICS
        int controller = 0;
#endif
        update_from_explmix(team, Real(1), one, one, one, one, eddy, nact,
                            mact, drops, inter, cloud, old, next,
#ifdef MAM4XX_EVAL_DIAGNOSTICS
                            controller,
#endif
                            top, op, om, kp, km, saved, opts, ws, &status);
        Kokkos::single(Kokkos::PerTeam(team),
                       [&]() { diag.accumulate(0, true, status); });
      });
  const auto host = Kokkos::HostSpace();
  const auto result = Kokkos::create_mirror_view_and_copy(host, drops);
  REQUIRE(Kokkos::create_mirror_view_and_copy(host, diag.fields[0])(0) ==
          expected_steps);
  REQUIRE(Kokkos::create_mirror_view_and_copy(host, diag.fields[1])(0) == 0);
  REQUIRE(result(top) + result(top + 1) == Approx(1.0));
  return result(top);
}

TEST_CASE("mam4_aci_ndrop_options") {
  ekat::ParameterList defaults;
  const auto opts = ndrop_mixing_options(defaults);
  REQUIRE(opts.integrator == MixingIntegrator::ForwardEuler);
  REQUIRE(opts.policy == ImplicitSubstepPolicy::ControllerCount);
  const Real baseline = mix(opts, 2);
  const Real explicit_fe = mix(options("forward_euler", "controller"), 2);
  REQUIRE(std::memcmp(&baseline, &explicit_fe, sizeof(Real)) == 0);
  REQUIRE(baseline == Real(0.53125));
  for (const std::string method : {"imex", "backward_euler"}) {
    const auto expected = method == "imex" ? MixingIntegrator::IMEX
                                           : MixingIntegrator::BackwardEuler;
    const auto matched = options(method, "controller");
    const auto single = options(method, "single");
    REQUIRE(matched.integrator == expected);
    REQUIRE(single.integrator == expected);
    REQUIRE(mix(matched, 2) == Approx(0.5 * (1 + 1 / (1.75 * 1.75))));
    REQUIRE(mix(single, 1) == Approx(0.7));
  }
  REQUIRE_THROWS(options("forward_euler", "single"));
  REQUIRE_THROWS(options("unknown", "controller"));
  REQUIRE_THROWS(options("imex", "unknown"));
}

TEST_CASE("mam4_aci_ndrop_subcycles") {
  NdropMixingDiagnostics diag;
  for (auto &field : diag.fields)
    field = View1D("counter", 2);
  Kokkos::parallel_for("ndrop_subcycles", 2, KOKKOS_LAMBDA(int col) {
    for (int i = 0; i < 6; ++i) {
      MixingStatus s;
      s.nsubmix_executed = 3;
      s.fallback_count = i == 0 ? 2 : (i == 2 ? 1 : 0);
      s.material_negative_count = i == 0 ? 1 : 0;
      s.input_negative_count = i == 2 ? 4 : 0;
      diag.accumulate(col, i == 0, s);
    }
    if (col == 1) {
      MixingStatus s;
      s.nsubmix_executed = 1;
      diag.accumulate(col, true, s);
    }
  });
  const int totals[] = {18, 3, 1, 4, 6, 2, 1, 1};
  const int reset[] = {1, 0, 0, 0, 1, 0, 0, 0};
  for (int i = 0; i < diag.size; ++i) {
    INFO(diag.names[i]);
    auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), diag.fields[i]);
    REQUIRE(h(0) == totals[i]);
    REQUIRE(h(1) == reset[i]);
  }
}
}  // namespace
