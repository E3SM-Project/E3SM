// Gas-mass conservation test for the ZM convective tracer transport applied
// in mam4_wetscav (MAMWetscav::zm_tracer_transport_column).
//
// The test follows the same path as MAMWetscav::run_impl:
//   1. start from a wet state (wet_aero, wet_atm): EAMxx tracers are wet;
//   2. convert it to dry mixing ratios as MAMGenericInterface::pre_process
//      does (compute_dry_mixing_ratios);
//   3. run zm_tracer_transport_column on the dry state (is_dry = true) or
//      on the wet state (is_dry = false).
//
// ZM transport is a pure vertical redistribution inside the convective
// plume, so it must leave the column burden of every transported gas
//
//     M_g = sum_k q_dry_g(k) * pdel_dry(k) / gravit
//         = sum_k q_wet_g(k) * pdel(k) / gravit        [kg/m2]
//
// unchanged, for both values of the namelist option
// zm_tracer_transport_is_dry (zm.is_dry):
//   is_dry = true : dry formulation on dry_aero, conserves
//                   sum_k q_dry(k) * pdel_dry(k);
//   is_dry = false: moist formulation on wet_aero, conserves
//                   sum_k q_wet(k) * pdel(k).
//
// The column has an idealized plume and a humidity profile that varies with
// height (so pdel_dry differs from pdel by a non-uniform factor). The
// transport is run once for each option.

#include <catch2/catch.hpp>

#include "physics/mam/eamxx_mam_wetscav_process_interface.hpp"
#include "physics/mam/eamxx_mam_wetscav_functions.hpp"

#include <ekat_subview_utils.hpp>
#include <ekat_team_policy_utils.hpp>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#ifdef EAMXX_HAS_ZM

namespace {

using namespace scream;

using KT      = ekat::KokkosTypes<DefaultDevice>;
using view_1d = KT::view_1d<Real>;
using view_2d = KT::view_2d<Real>;
using ZMF     = MAMWetscav::ZMF;
using TPF     = ekat::TeamPolicyFactory<KT::ExeSpace>;

constexpr int pcnst = mam4::aero_model::pcnst;
constexpr int ngas  = mam4::AeroConfig::num_gas_ids();
constexpr int nmode = mam4::AeroConfig::num_modes();

// Allocate the interstitial aerosol and gas views of an AerosolState
// (cloudborne views are left null; pre_process skips them).
void allocate_aero_state(mam_coupling::AerosolState &aero, const int ncol,
                         const int nlev, const std::string &prefix) {
  for(int m = 0; m < nmode; ++m) {
    aero.int_aero_nmr[m] =
        view_2d(prefix + "_nmr_" + std::to_string(m), ncol, nlev);
    for(int a = 0; a < mam4::num_species_mode(m); ++a) {
      aero.int_aero_mmr[m][a] = view_2d(
          prefix + "_mmr_" + std::to_string(m) + "_" + std::to_string(a), ncol,
          nlev);
    }
  }
  for(int g = 0; g < ngas; ++g) {
    aero.gas_mmr[g] = view_2d(prefix + "_gas_" + std::to_string(g), ncol, nlev);
  }
}

// Copy all gas mixing ratios of an AerosolState (column 0) to the host
std::vector<std::vector<Real>> gases_to_host(
    const mam_coupling::AerosolState &aero, const int nlev) {
  std::vector<std::vector<Real>> q(ngas, std::vector<Real>(nlev));
  for(int g = 0; g < ngas; ++g) {
    const auto h = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),
                                                       aero.gas_mmr[g]);
    for(int k = 0; k < nlev; ++k) q[g][k] = h(0, k);
  }
  return q;
}

}  // namespace

// Run the transport on one synthetic column with the given formulation and
// check conservation of the matching column burden.
void run_zm_transport_conservation(const bool is_dry) {
  const int ncol   = 1;
  const int nlev   = mam4::nlev;   // pre_process works on mam4::nlev levels
  const int kk_top = nlev / 2 - 6; // ZM cloud top level index (0 = top)
  const int mx     = nlev - 12;    // ZM cloud base level index
  const Real dt    = 300;          // [s]
  const Real gravit      = ZMF::PC::gravit.value;
  const Real kgm2s_to_mb = gravit / ZMF::ZMC::mb_to_pa;
  const Real pi          = 3.14159265358979323846;

  REQUIRE(kk_top > 0);
  REQUIRE(mx > kk_top + 10);

  // ---------------------------------------------------------------------
  // Host profiles: wet state as stored in the field manager
  // ---------------------------------------------------------------------
  std::vector<Real> pdel(nlev), pdel_dry(nlev), qv(nlev), T(nlev), pmid(nlev);
  std::vector<Real> pint(nlev + 1);
  pint[0] = 100;  // model-top pressure [Pa]
  for(int k = 0; k < nlev; ++k) {
    // Moist layer thickness [Pa]: thin aloft, thick near the surface
    pdel[k] = 1000 + 1000 * Real(k) / (nlev - 1);
    // Wet water vapor [kg/kg moist air]: ~0.02 at the surface, ~1e-6 aloft
    qv[k] = 0.02 * std::exp(-Real(nlev - 1 - k) / 10) + 1e-6;
    // pseudo_density_dry, as defined in EAMxx
    pdel_dry[k] = pdel[k] * (1 - qv[k]);
    T[k]        = 200 + 90 * Real(k) / (nlev - 1);
    pmid[k]     = pint[k] + 0.5 * pdel[k];
    pint[k + 1] = pint[k] + pdel[k];
  }

  // Wet gas mixing ratios: smooth and strictly positive (no clipping)
  std::vector<std::vector<Real>> q_wet(ngas, std::vector<Real>(nlev));
  for(int g = 0; g < ngas; ++g)
    for(int k = 0; k < nlev; ++k)
      q_wet[g][k] = 1e-9 * (1 + g) * (1 + Real(k) / nlev) *
                    (1 + 0.5 * std::sin(0.3 * k + g));

  // ZM plume: up/downdraft mass fluxes [kg/m2/s], zero at/above cloud top
  // and below cloud base so the column is closed
  auto mflx_up_h = Kokkos::create_mirror_view(view_2d("mflx_up", ncol, nlev));
  auto mflx_dn_h = Kokkos::create_mirror_view(view_2d("mflx_dn", ncol, nlev));
  auto entr_up_h = Kokkos::create_mirror_view(view_2d("entr_up", ncol, nlev));
  auto detr_up_h = Kokkos::create_mirror_view(view_2d("detr_up", ncol, nlev));
  auto entr_dn_h = Kokkos::create_mirror_view(view_2d("entr_dn", ncol, nlev));
  for(int k = 0; k < nlev; ++k) {
    Real mu = 0, md = 0;
    if(k > kk_top && k <= mx) {
      mu = 0.03 * std::sin(pi * (k - kk_top) / (mx - kk_top + 1));
      if(k > kk_top + 10) md = -0.3 * mu;
    }
    mflx_up_h(0, k) = mu;
    mflx_dn_h(0, k) = md;
  }
  // Entrainment/detrainment rates [1/s] consistent with the flux profiles.
  // ZM convention: mu(k), md(k) are at the top interface of layer k, and
  //   mu(k) = mu(k+1) + (eu(k) - du(k)) * dp(k)   (updraft, flows up)
  //   md(k+1) = md(k) - ed(k) * dp(k)              (downdraft, md <= 0)
  for(int k = 0; k < nlev; ++k) {
    const Real dp_mb  = pdel[k] / ZMF::ZMC::mb_to_pa;
    const Real mu_kp1 = (k + 1 < nlev) ? mflx_up_h(0, k + 1) : Real(0);
    const Real md_kp1 = (k + 1 < nlev) ? mflx_dn_h(0, k + 1) : Real(0);
    const Real dmu    = (mflx_up_h(0, k) - mu_kp1) * kgm2s_to_mb;
    const Real dmd    = (mflx_dn_h(0, k) - md_kp1) * kgm2s_to_mb;
    entr_up_h(0, k) = std::max(Real(0), dmu) / dp_mb;
    detr_up_h(0, k) = std::max(Real(0), -dmu) / dp_mb;
    entr_dn_h(0, k) = std::max(Real(0), dmd) / dp_mb;
  }

  // ---------------------------------------------------------------------
  // Build the wet/dry MAM state and convert it as pre_process does
  // ---------------------------------------------------------------------
  mam_coupling::AerosolState wet_aero, dry_aero;
  mam_coupling::WetAtmosphere wet_atm;
  mam_coupling::DryAtmosphere dry_atm;

  auto to_device_2d = [&](const std::string &name, const std::vector<Real> &v,
                          const int n) {
    view_2d d(name, ncol, n);
    auto h = Kokkos::create_mirror_view(d);
    for(int k = 0; k < n; ++k) h(0, k) = v[k];
    Kokkos::deep_copy(d, h);
    return d;
  };
  const std::vector<Real> zeros(nlev, 0);

  // wet atmosphere (z_mid/z_iface/dz are only allocated: not used here)
  const view_2d p_del  = to_device_2d("pseudo_density", pdel, nlev);
  wet_atm.p_del   = p_del;
  wet_atm.qv      = to_device_2d("qv", qv, nlev);
  wet_atm.qc      = to_device_2d("qc", zeros, nlev);
  wet_atm.nc      = to_device_2d("nc", zeros, nlev);
  wet_atm.qi      = to_device_2d("qi", zeros, nlev);
  wet_atm.ni      = to_device_2d("ni", zeros, nlev);
  wet_atm.z_mid   = view_2d("z_mid", ncol, nlev);
  wet_atm.z_iface = view_2d("z_iface", ncol, nlev + 1);
  wet_atm.dz      = view_2d("dz", ncol, nlev);

  // dry atmosphere: qv/qc/nc/qi/ni and w_updraft are only allocated (zero),
  // as atmosphere_for_column requires them; the transport does not use them
  view_1d pblh("pblh", ncol), phis("phis", ncol);
  Kokkos::deep_copy(pblh, 1000);
  dry_atm.z_surf    = 0;
  dry_atm.T_mid     = to_device_2d("T_mid", T, nlev);
  dry_atm.p_mid     = to_device_2d("p_mid", pmid, nlev);
  dry_atm.qv        = view_2d("qv_dry", ncol, nlev);
  dry_atm.qc        = view_2d("qc_dry", ncol, nlev);
  dry_atm.nc        = view_2d("nc_dry", ncol, nlev);
  dry_atm.qi        = view_2d("qi_dry", ncol, nlev);
  dry_atm.ni        = view_2d("ni_dry", ncol, nlev);
  dry_atm.p_del     = p_del;  // as in populate_dry_atm (pseudo_density)
  dry_atm.p_int     = to_device_2d("p_int", pint, nlev + 1);
  dry_atm.cldfrac   = to_device_2d("cldfrac", zeros, nlev);
  dry_atm.w_updraft = view_2d("w_updraft", ncol, nlev);
  dry_atm.pblh      = pblh;
  dry_atm.phis      = phis;
  dry_atm.omega     = to_device_2d("omega", zeros, nlev);

  // aerosol states: wet gases from the profiles above, aerosols zero
  allocate_aero_state(wet_aero, ncol, nlev, "wet");
  allocate_aero_state(dry_aero, ncol, nlev, "dry");
  for(int g = 0; g < ngas; ++g) {
    auto h = Kokkos::create_mirror_view(wet_aero.gas_mmr[g]);
    for(int k = 0; k < nlev; ++k) h(0, k) = q_wet[g][k];
    Kokkos::deep_copy(wet_aero.gas_mmr[g], h);
  }

  // wet -> dry gas/aerosol mixing ratios, as in
  // MAMGenericInterface::pre_process (called by MAMWetscav::run_impl).
  // Only the aerosol state is needed by the transport: dry_atm water
  // species, layer heights and updraft velocities are not computed here.
  using ThreadTeam = mam4::ThreadTeam;
  const int ncol_ = ncol, nlev_ = nlev;
  const auto scan_policy = TPF::get_thread_range_parallel_scan_team_policy(ncol_, nlev_);
  Kokkos::parallel_for(
      scan_policy, KOKKOS_LAMBDA(const ThreadTeam &team) {
        const int i = team.league_rank();  // column index

        mam_coupling::compute_dry_mixing_ratios(team, wet_atm, wet_aero,
                                                dry_aero, i);
      });
  Kokkos::fence();
  const auto q_dry = gases_to_host(dry_aero, nlev);

  // pre_process must not change the column burden:
  //   sum q_dry * pdel_dry == sum q_wet * pdel
  for(int g = 0; g < ngas; ++g) {
    Real M_wet = 0, M_dry = 0;
    for(int k = 0; k < nlev; ++k) {
      M_wet += q_wet[g][k] * pdel[k];
      M_dry += q_dry[g][k] * pdel_dry[k];
    }
    REQUIRE(std::abs(M_dry - M_wet) <= 1e-12 * M_wet);
  }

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

  view_2d mflx_up("mflx_up", ncol, nlev), mflx_dn("mflx_dn", ncol, nlev);
  view_2d entr_up("entr_up", ncol, nlev), detr_up("detr_up", ncol, nlev);
  view_2d entr_dn("entr_dn", ncol, nlev);
  Kokkos::deep_copy(mflx_up, mflx_up_h);
  Kokkos::deep_copy(mflx_dn, mflx_dn_h);
  Kokkos::deep_copy(entr_up, entr_up_h);
  Kokkos::deep_copy(detr_up, detr_up_h);
  Kokkos::deep_copy(entr_dn, entr_dn_h);

  view_1d cldtop("cldtop", ncol), msemax("msemax", ncol);
  view_1d activity("activity", ncol);
  Kokkos::deep_copy(cldtop, Real(kk_top));
  Kokkos::deep_copy(msemax, Real(mx));
  Kokkos::deep_copy(activity, Real(1));

  const auto policy = TPF::get_default_team_policy(ncol, nlev);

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
  zm.work        = view_2d("work", ncol,
                           MAMWetscav::zm_tracer_transport_work_len(nlev));
  zm.wsm         = ZMF::WorkspaceManager(pcnst * nlev, 10, policy);
  zm.runtime_opt = ZMF::ZmRuntimeOpt();
  zm.runtime_opt.zm_microp = false;
  // ZM formulation under test (namelist zm_tracer_transport_is_dry)
  zm.is_dry      = is_dry;
  zm.ktm         = kk_top;
  zm.kbm         = mx;

  // ---------------------------------------------------------------------
  // Run the transport as in MAMWetscav::run_impl: dry state with the dry
  // formulation, or wet (EAMxx) tracers with the moist formulation
  // ---------------------------------------------------------------------
  const mam_coupling::AerosolState aero = is_dry ? dry_aero : wet_aero;
  const std::vector<Real> &dp_weight = is_dry ? pdel_dry : pdel;
  const auto q_before = gases_to_host(aero, nlev);

  const view_2d p_del_dry =
      to_device_2d("pseudo_density_dry", pdel_dry, nlev);
  Kokkos::parallel_for(
      "zm_transport_conservation_test", policy,
      KOKKOS_LAMBDA(const mam4::ThreadTeam &team) {
        const int icol = team.league_rank();
        const auto atm =
            mam_coupling::atmosphere_for_column(wet_atm, dry_atm, icol);
        const mam4::Prognostics progs =
            mam_coupling::interstitial_aerosols_for_column(aero, icol);
        MAMWetscav::zm_tracer_transport_column(team, zm, icol, nlev, dt, atm,
                                               progs, dry_atm.p_del,
                                               p_del_dry);
      });
  Kokkos::fence();

  const auto q_after = gases_to_host(aero, nlev);

  // ---------------------------------------------------------------------
  // Check column-integrated gas mass before/after transport
  // ---------------------------------------------------------------------
  const Real tol = 1e-10;
  for(int g = 0; g < ngas; ++g) {
    Real M0 = 0, M1 = 0, max_change = 0;
    for(int k = 0; k < nlev; ++k) {
      // No level may hit the zero clip in zm_tracer_transport_column, since
      // clipping adds mass and would hide (or fake) a conservation error.
      REQUIRE(q_after[g][k] > 0);
      M0 += q_before[g][k] * dp_weight[k] / gravit;
      M1 += q_after[g][k]  * dp_weight[k] / gravit;
      max_change =
          std::max(max_change, std::abs(q_after[g][k] - q_before[g][k]));
    }
    const Real rel = std::abs(M1 - M0) / M0;
    std::cout << std::scientific << std::setprecision(6)
              << "is_dry = " << std::boolalpha << is_dry << ", gas " << g
              << ": column burden rel. change = " << rel
              << ", max |dq| = " << max_change << "\n";

    // Transport must actually move mass, otherwise the test is vacuous
    REQUIRE(max_change > 0);
    // Column burden must be conserved with either formulation
    REQUIRE(rel <= tol);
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
