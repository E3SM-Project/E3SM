// Gas-mass conservation test for the ZM convective tracer transport applied
// in mam4_wetscav (MAMWetscav::zm_tracer_transport_column).
//
// ZM transport is a pure vertical redistribution inside the convective
// plume, so it must leave the column burden of every transported gas
// unchanged. Which burden is conserved depends on the formulation selected
// by the namelist option zm_tracer_transport_is_dry (zm.is_dry):
//
//   is_dry = true  (dry formulation, default; MAM tracers are dry mmr)
//       M_g = sum_k q_g(k) * pdel_dry(k) / gravit      [kg/m2]
//   is_dry = false (moist formulation)
//       M_g = sum_k q_g(k) * pdel(k) / gravit          [kg/m2]
//
// The test builds one synthetic column with an idealized plume and a
// humidity profile that varies with height (so pdel_dry differs from pdel
// by a non-uniform factor), runs the transport once for each option, and
// checks that the corresponding M_g is conserved for every gas.

#include <catch2/catch.hpp>

#include "physics/mam/eamxx_mam_wetscav_process_interface.hpp"
#include "physics/mam/eamxx_mam_wetscav_functions.hpp"

#include <ekat_subview_utils.hpp>
#include <ekat_team_policy_utils.hpp>

#include <cmath>
#include <iomanip>
#include <iostream>

#ifdef EAMXX_HAS_ZM

namespace {

using namespace scream;

using KT       = ekat::KokkosTypes<DefaultDevice>;
using view_1d  = KT::view_1d<Real>;
using view_2d  = KT::view_2d<Real>;
using ZMF      = MAMWetscav::ZMF;
using TPF      = ekat::TeamPolicyFactory<KT::ExeSpace>;

constexpr int pcnst = mam4::aero_model::pcnst;
constexpr int ngas  = mam4::AeroConfig::num_gas_ids();
constexpr int nmode = mam4::AeroConfig::num_modes();

// Number of interstitial aerosol fields (mass mixing ratios + numbers)
int num_interstitial_aero_fields() {
  int n = 0;
  for(int m = 0; m < nmode; ++m) n += mam4::num_species_mode(m) + 1;
  return n;
}

}  // namespace

// Run the transport on one synthetic column with the given formulation and
// check conservation of the matching column burden.
void run_zm_transport_conservation(const bool is_dry) {
  const int nlev   = 72;
  const int kk_top = 30;  // ZM cloud top level index (0 = model top)
  const int mx     = 60;  // ZM cloud base level index
  const Real dt    = 300;  // [s]
  const Real gravit = ZMF::PC::gravit.value;
  const Real kgm2s_to_mb = gravit / ZMF::ZMC::mb_to_pa;

  // ---------------------------------------------------------------------
  // Host profiles
  // ---------------------------------------------------------------------
  auto pdel_h     = Kokkos::create_mirror_view(view_1d("pdel", nlev));
  auto pdel_dry_h = Kokkos::create_mirror_view(view_1d("pdel_dry", nlev));
  auto qv_h       = Kokkos::create_mirror_view(view_1d("qv", nlev));
  auto mflx_up_h  = Kokkos::create_mirror_view(view_2d("mflx_up", 1, nlev));
  auto mflx_dn_h  = Kokkos::create_mirror_view(view_2d("mflx_dn", 1, nlev));
  auto entr_up_h  = Kokkos::create_mirror_view(view_2d("entr_up", 1, nlev));
  auto detr_up_h  = Kokkos::create_mirror_view(view_2d("detr_up", 1, nlev));
  auto entr_dn_h  = Kokkos::create_mirror_view(view_2d("entr_dn", 1, nlev));

  const Real pi = 3.14159265358979323846;
  for(int k = 0; k < nlev; ++k) {
    // Moist layer thickness [Pa]: thin aloft, thick near the surface
    pdel_h(k) = 1000 + 1000 * Real(k) / (nlev - 1);
    // Water vapor [kg/kg]: ~0.02 at the surface, ~1e-6 aloft
    qv_h(k) = 0.02 * std::exp(-Real(nlev - 1 - k) / 10) + 1e-6;
    pdel_dry_h(k) = pdel_h(k) * (1 - qv_h(k));

    // Updraft (> 0) and downdraft (<= 0) mass fluxes [kg/m2/s], zero at and
    // above cloud top and below cloud base so the column is closed.
    Real mu = 0, md = 0;
    if(k > kk_top && k <= mx) {
      mu = 0.03 * std::sin(pi * (k - kk_top) / (mx - kk_top + 1));
      if(k > kk_top + 10) md = -0.3 * mu;
    }
    mflx_up_h(0, k) = mu;
    mflx_dn_h(0, k) = md;
  }

  // Entrainment/detrainment rates [1/s] consistent with the flux profiles
  // ZM convention: mu(k), md(k) are at the top interface of layer k, and
  //   mu(k) = mu(k+1) + (eu(k) - du(k)) * dp(k)   (updraft, flows up)
  //   md(k+1) = md(k) - ed(k) * dp(k)              (downdraft, md <= 0)
  for(int k = 0; k < nlev; ++k) {
    const int kp1      = std::min(nlev - 1, k + 1);
    const Real dp_mb   = pdel_h(k) / ZMF::ZMC::mb_to_pa;
    const Real dmu     = (mflx_up_h(0, k) - (k + 1 < nlev ? mflx_up_h(0, kp1) : 0)) * kgm2s_to_mb;
    const Real dmd     = (mflx_dn_h(0, k) - (k + 1 < nlev ? mflx_dn_h(0, kp1) : 0)) * kgm2s_to_mb;
    entr_up_h(0, k) = std::max(Real(0), dmu) / dp_mb;
    detr_up_h(0, k) = std::max(Real(0), -dmu) / dp_mb;
    entr_dn_h(0, k) = std::max(Real(0), dmd) / dp_mb;
  }

  // ---------------------------------------------------------------------
  // Device views
  // ---------------------------------------------------------------------
  view_1d pdel("pdel", nlev), qv("qv", nlev);
  view_2d mflx_up("mflx_up", 1, nlev), mflx_dn("mflx_dn", 1, nlev);
  view_2d entr_up("entr_up", 1, nlev), detr_up("detr_up", 1, nlev);
  view_2d entr_dn("entr_dn", 1, nlev);
  Kokkos::deep_copy(pdel, pdel_h);
  Kokkos::deep_copy(qv, qv_h);
  Kokkos::deep_copy(mflx_up, mflx_up_h);
  Kokkos::deep_copy(mflx_dn, mflx_dn_h);
  Kokkos::deep_copy(entr_up, entr_up_h);
  Kokkos::deep_copy(detr_up, detr_up_h);
  Kokkos::deep_copy(entr_dn, entr_dn_h);

  // Moist and dry pseudo density as (ncol=1, nlev), as passed by run_impl
  view_2d p_del("p_del", 1, nlev), p_del_dry("p_del_dry", 1, nlev);
  Kokkos::deep_copy(Kokkos::subview(p_del, 0, Kokkos::ALL), pdel);
  {
    auto h = Kokkos::create_mirror_view(p_del_dry);
    for(int k = 0; k < nlev; ++k) h(0, k) = pdel_dry_h(k);
    Kokkos::deep_copy(p_del_dry, h);
  }

  // ---------------------------------------------------------------------
  // mam4 column state
  // ---------------------------------------------------------------------
  // Atmosphere: 12 profiles (interface pressure needs nlev+1)
  view_2d atm_store("atm_store", 12, nlev + 1);
  Kokkos::deep_copy(atm_store, 0);
  {
    auto atm_store_h = Kokkos::create_mirror_view(atm_store);
    Kokkos::deep_copy(atm_store_h, 0);
    Real pint = 100;  // model-top pressure [Pa]
    for(int k = 0; k < nlev; ++k) {
      atm_store_h(0, k)  = 250;                         // T [K]
      atm_store_h(1, k)  = pint + 0.5 * pdel_h(k);      // p_mid [Pa]
      atm_store_h(2, k)  = qv_h(k);                     // qv [kg/kg]
      atm_store_h(8, k)  = pdel_h(k);                   // hydrostatic dp
      atm_store_h(9, k)  = pint;                        // p_int
      pint += pdel_h(k);
    }
    atm_store_h(9, nlev) = pint;
    Kokkos::deep_copy(atm_store, atm_store_h);
  }
  auto row = [&](const int i) { return ekat::subview(atm_store, i); };
  const mam4::Atmosphere atm(nlev, row(0), row(1), row(2), row(3), row(4),
                             row(5), row(6), row(7), row(8), row(9), row(10),
                             row(11), /*pblh=*/1000);

  // Prognostics: gases + interstitial aerosols
  const int nprog = ngas + num_interstitial_aero_fields();
  view_2d prog_store("prog_store", nprog, nlev);
  mam4::Prognostics progs(nlev);
  {
    int i = 0;
    for(int g = 0; g < ngas; ++g) progs.q_gas[g] = ekat::subview(prog_store, i++);
    for(int m = 0; m < nmode; ++m) {
      for(int a = 0; a < mam4::num_species_mode(m); ++a)
        progs.q_aero_i[m][a] = ekat::subview(prog_store, i++);
      progs.n_mode_i[m] = ekat::subview(prog_store, i++);
    }
  }
  // Smooth, strictly positive gas profiles (no clipping at zero); aerosols
  // are set to zero and are not transported in this test.
  auto prog_store_h = Kokkos::create_mirror_view(prog_store);
  Kokkos::deep_copy(prog_store_h, 0);
  for(int g = 0; g < ngas; ++g)
    for(int k = 0; k < nlev; ++k)
      prog_store_h(g, k) = 1e-9 * (1 + g) * (1 + Real(k) / nlev) *
                           (1 + 0.5 * std::sin(0.3 * k + g));
  Kokkos::deep_copy(prog_store, prog_store_h);
  const auto q_before_h = Kokkos::create_mirror(prog_store);
  Kokkos::deep_copy(q_before_h, prog_store_h);

  // ---------------------------------------------------------------------
  // ZM transport inputs: transport gases only
  // ---------------------------------------------------------------------
  Kokkos::View<bool *> doconvtran("doconvtran", pcnst);
  {
    auto h = Kokkos::create_mirror_view(doconvtran);
    for(int m = 0; m < pcnst; ++m) h(m) = false;
    for(int g = 0; g < ngas; ++g) h(mam4::utils::gasses_start_ind() + g) = true;
    Kokkos::deep_copy(doconvtran, h);
  }
  view_2d fracis("fracis", nlev, pcnst);
  Kokkos::deep_copy(fracis, 1.0);

  view_1d cldtop("cldtop", 1), msemax("msemax", 1), activity("activity", 1);
  Kokkos::deep_copy(cldtop, Real(kk_top));
  Kokkos::deep_copy(msemax, Real(mx));
  Kokkos::deep_copy(activity, Real(1));

  const auto policy = TPF::get_default_team_policy(1, nlev);

  MAMWetscav::ZmTransportInputs zm;
  zm.enabled     = true;
  zm.cldtop_klev = cldtop;
  zm.msemax_klev = msemax;
  zm.activity    = activity;
  zm.mflx_up     = mflx_up;
  zm.mflx_dn     = mflx_dn;
  zm.entr_up     = entr_up;
  zm.detr_up     = detr_up;
  zm.entr_dn     = entr_dn;
  zm.doconvtran  = doconvtran;
  zm.fracis      = fracis;
  zm.work        = view_2d("work", 1, MAMWetscav::zm_tracer_transport_work_len(nlev));
  zm.wsm         = ZMF::WorkspaceManager(pcnst * nlev, 10, policy);
  zm.runtime_opt = ZMF::ZmRuntimeOpt();
  zm.runtime_opt.zm_microp = false;
  // ZM formulation under test (namelist zm_tracer_transport_is_dry)
  zm.is_dry      = is_dry;
  zm.ktm         = kk_top;
  zm.kbm         = mx;

  // ---------------------------------------------------------------------
  // Run the transport for the single column
  // ---------------------------------------------------------------------
  const view_2d p_del_c = p_del;
  const view_2d p_del_dry_c = p_del_dry;
  Kokkos::parallel_for(
      "zm_transport_conservation_test", policy,
      KOKKOS_LAMBDA(const mam4::ThreadTeam &team) {
        MAMWetscav::zm_tracer_transport_column(team, zm, 0, nlev, dt, atm,
                                               progs, p_del_c, p_del_dry_c);
      });
  Kokkos::fence();

  auto q_after_h = Kokkos::create_mirror_view(prog_store);
  Kokkos::deep_copy(q_after_h, prog_store);

  // ---------------------------------------------------------------------
  // Check column-integrated gas mass before/after transport
  // ---------------------------------------------------------------------
  const Real tol = 1e-10;
  for(int g = 0; g < ngas; ++g) {
    Real M0_dry = 0, M1_dry = 0, M0_moist = 0, M1_moist = 0, max_change = 0;
    for(int k = 0; k < nlev; ++k) {
      // No level may hit the zero clip in zm_tracer_transport_column, since
      // clipping adds mass and would hide (or fake) a conservation error.
      REQUIRE(q_after_h(g, k) > 0);
      M0_dry   += q_before_h(g, k) * pdel_dry_h(k) / gravit;
      M1_dry   += q_after_h(g, k)  * pdel_dry_h(k) / gravit;
      M0_moist += q_before_h(g, k) * pdel_h(k) / gravit;
      M1_moist += q_after_h(g, k)  * pdel_h(k) / gravit;
      max_change = std::max(max_change,
                            std::abs(q_after_h(g, k) - q_before_h(g, k)));
    }
    const Real rel_dry   = std::abs(M1_dry - M0_dry) / M0_dry;
    const Real rel_moist = std::abs(M1_moist - M0_moist) / M0_moist;
    std::cout << std::scientific << std::setprecision(6)
              << "is_dry = " << std::boolalpha << is_dry
              << ", gas " << g << ": dry-mass rel. change = " << rel_dry
              << ", moist-weighted rel. change = " << rel_moist
              << ", max |dq| = " << max_change << "\n";

    // Transport must actually move mass, otherwise the test is vacuous
    REQUIRE(max_change > 0);
    if(is_dry) {
      // dry formulation: dry-air column burden must be conserved
      REQUIRE(rel_dry <= tol);
    } else {
      // moist formulation: moist-air weighted burden must be conserved
      REQUIRE(rel_moist <= tol);
    }
  }
}

TEST_CASE("mam_wetscav_zm_transport_gas_mass_conservation",
          "[mam][wetscav][zm]") {
  SECTION("is_dry = true (dry formulation)") {
    run_zm_transport_conservation(true);
  }
  SECTION("is_dry = false (moist formulation)") {
    run_zm_transport_conservation(false);
  }
}

#endif  // EAMXX_HAS_ZM
