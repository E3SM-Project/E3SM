#include <physics/mam/eamxx_mam_aci_process_interface.hpp>

// ACI functions are stored in the following hpp file
#include <physics/mam/eamxx_mam_aci_functions.hpp>

// For EKAT units package
#include <physics/mam/physical_limits.hpp>

#include <ekat_team_policy_utils.hpp>
#include <ekat_units.hpp>

/*
-----------------------------------------------------------------
NOTES:
1. w_variance assumes that we are using SE dycore. If we use EUL
dycore, we need to get its value from previous dynamic time step

2. w_variance and eddy_diff_heat are at midpoints in EAMxx, we
derived their interface values using boundary conditions to be
the top and botton values of the mid point arrays. We assume that
this assumption should not cause any issues.

FUTURE WORK:
1. MAM4xx submodule should point to MAM4xx main branch
2. Link hetrozenous freezing outputs to microphysics
3. Add postcondition and invariant checks
5. Resolve comments about top_lev
6. Avoid using c-style static arrays in ptend and other arrays
7. Use std::string rather than c-strings
8. Remove a Kokkos:fence and combine two kernels while computing w_sec_int_
9. Fix double counting of tracer advection by modifying SHOC.
10. A git issue for computing top_lev, moving liq_cldfrac in ACI and using TKE
directly
14. Merge kernels so that we are not calling one from another
16. improve the way qqcw is populated
17.delete fence mentioned by Luca
-----------------------------------------------------------------
*/

namespace scream {
MAMAci::MAMAci(const ekat::Comm &comm, const ekat::ParameterList &params)
    : MAMGenericInterface(comm, params) {
  // Asserts for the runtime or namelist options
  EKAT_REQUIRE_MSG(m_params.isParameter("wsubmin"),
                   "ERROR: wsubmin is missing from mam_aci parameter list.");
  EKAT_REQUIRE_MSG(m_params.isParameter("enable_aero_vertical_mix"),
                   "ERROR: enable_aero_vertical_mix is missing from mam_aci "
                   "parameter list.");
  EKAT_REQUIRE_MSG(
      m_params.isParameter("top_level_mam4xx"),
      "ERROR: top_level_mam4xx is missing from mam_aci parameter list.");
  check_fields_intervals_ =
      m_params.get<bool>("create_fields_interval_checks", false);

  mixing_options_ = detail::ndrop_mixing_options(m_params);
}

// ================================================================
//  SET_GRIDS
// ================================================================
void MAMAci::create_requests() {
  // set grid for all the inputs and outputs
  // use physics grid
  grid_ = m_grids_manager->get_grid("physics");

  // Name of the grid
  const auto &grid_name = grid_->name();

  ncol_ = grid_->get_num_local_dofs();       // Number of columns on this rank
  nlev_ = grid_->get_num_vertical_levels();  // Number of levels per column
  len_temporary_views_ = get_len_temporary_views();
  buffer_.set_num_scratch(num_2d_scratch_);
  buffer_.set_len_temporary_views(len_temporary_views_);

  // Define the different field layouts that will be used for this process
  using namespace ShortFieldTagsNames;

  // Layout for 2D (2d horiz) variable
  const FieldLayout scalar2d = grid_->get_2d_scalar_layout();

  // Layout for 3D (2d horiz X 1d vertical) variable defined at mid-level and
  // interfaces
  const FieldLayout scalar3d_mid = grid_->get_3d_scalar_layout(LEV);

  using namespace ekat::units;
  constexpr auto n_unit = 1 / kg;  // units of number mixing ratios of tracers

  add_tracers_wet_atm();
  add_fields_dry_atm();

  // cloud liquid number mixing ratio [1/kg]
  // NOTE: Advected by dynamics only, ACI vertically mixes nc
  // Updates to nc from ACI are applied in P3 microphysics
  add_tracer<Required>("nc", grid_, n_unit, 1, TracerAdvection::DynamicsOnly);
  
  constexpr auto m2 = pow(m, 2);
  constexpr auto s2 = pow(s, 2);

  // NOTE: w_variance im microp_aero.F90 in EAM is at "itim_old" dynamics time
  // step. Since, we are using SE dycore, itim_old is 1 which is equivalent to
  // the current time step. For other dycores (such as EUL), it may be different
  // and we might need to revisit this.

  // Vertical velocity variance at midpoints
  add_field<Required>("w_variance", scalar3d_mid, m2 / s2, grid_name);

  // NOTE: "cldfrac_liq" is updated in SHOC. "cldfrac_liq" in C++ code is
  // equivalent to "alst" in the shoc_intr.F90. In the C++ code, it is used as
  // "shoc_cldfrac" and in the F90 code it is called "cloud_frac"

  // Liquid stratiform cloud fraction at midpoints
  add_field<Required>("cldfrac_liq", scalar3d_mid, none, grid_name);

  // Previous value of liquid stratiform cloud fraction at midpoints
  add_field<Required>("cldfrac_liq_prev", scalar3d_mid, none, grid_name);

  // Eddy diffusivity for heat
  add_field<Required>("eddy_diff_heat", scalar3d_mid, m2 / s, grid_name);

  // Number of modes
  constexpr int nmodes = mam4::AeroConfig::num_modes();

  // layout for 3D (ncol, nmodes, nlevs)
  FieldLayout scalar3d_mid_nmodes =
      grid_->get_3d_vector_layout(LEV, nmodes, "nmodes");

  // dry diameter of aerosols [m]
  add_field<Required>("dgnum", scalar3d_mid_nmodes, m, grid_name);

  // ========================================================================
  // Output from this whole process
  // ========================================================================

  // interstitial and cloudborne aerosol tracers of interest: mass (q) and
  // number (n) mixing ratios
  // add tracers, e.g., num_a1, soa_a1
  add_tracers_interstitial_aerosol();
  // add tracer gases, e.g., O3
  add_tracers_gases();
  // add fields e.g., num_c1, soa_c1
  add_fields_cloudborne_aerosol();

  // ------------------------------------------------------------------------
  // Output from ice nucleation process
  // ------------------------------------------------------------------------

  // number of activated aerosol for ice nucleation[#/kg]
  add_field<Computed>("ni_activated", scalar3d_mid, n_unit, grid_name);

  // ------------------------------------------------------------------------
  // Output from droplet activation process (dropmixnuc)
  // ------------------------------------------------------------------------

  // tendency in droplet number mixing ratio [#/kg/s]
  add_field<Computed>("nc_nuceat_tend", scalar3d_mid, n_unit / s, grid_name);

  // FIXME: [TEMPORARY]droplet number mixing ratio source tendency [#/kg/s]
  add_field<Computed>("nsource", scalar3d_mid, n_unit / s, grid_name);

#ifdef MAM4XX_EVAL_DIAGNOSTICS
  // Exact explicit vertical-mixing loop count from ndrop. The sum and maximum
  // aggregate all MAMAci calls in the enclosing physics step.
  add_field<Computed>("ndrop_nsubmix", scalar2d, none, grid_name);
  add_field<Computed>("ndrop_sum_nsubmix", scalar2d, none, grid_name);
  add_field<Computed>("ndrop_max_nsubmix", scalar2d, none, grid_name);
#endif

  for (const auto name : detail::NdropMixingDiagnostics::names)
    add_field<Computed>(name, scalar2d, none, grid_name);

  // FIXME: [TEMPORARY]droplet number mixing ratio tendency due to mixing
  // [#/kg/s]
  add_field<Computed>("ndropmix", scalar3d_mid, n_unit / s, grid_name);

  // FIXME: [TEMPORARY]droplet number as seen by ACI [#/kg]
  add_field<Computed>("nc_inp_to_aci", scalar3d_mid, n_unit / s, grid_name);
  constexpr auto cm_tmp = m / 100;         // FIXME: [TEMPORARY] remove this
  constexpr auto cm3    = pow(cm_tmp, 3);  // FIXME: [TEMPORARY] remove this
  // FIXME: [TEMPORARY] remove the following ccn outputs
  add_field<Computed>("ccn_0p02", scalar3d_mid, cm3, grid_name);
  add_field<Computed>("ccn_0p05", scalar3d_mid, cm3, grid_name);
  add_field<Computed>("ccn_0p1", scalar3d_mid, cm3, grid_name);
  add_field<Computed>("ccn_0p2", scalar3d_mid, cm3, grid_name);
  add_field<Computed>("ccn_0p5", scalar3d_mid, cm3, grid_name);
  add_field<Computed>("ccn_1p0", scalar3d_mid, cm3, grid_name);

  // ------------------------------------------------------------------------
  // Output from hetrozenous freezing
  // ------------------------------------------------------------------------

  constexpr auto cm = m / 100;

  // units of number mixing ratios of tracers
  constexpr auto frz_unit = 1 / (cm * cm * cm * s);
  //  heterogeneous freezing by immersion nucleation [cm^-3 s^-1]
  add_field<Computed>("hetfrz_immersion_nucleation_tend", scalar3d_mid,
                      frz_unit, grid_name);

  // heterogeneous freezing by contact nucleation [cm^-3 s^-1]
  add_field<Computed>("hetfrz_contact_nucleation_tend", scalar3d_mid, frz_unit,
                      grid_name);

  // heterogeneous freezing by deposition nucleation [cm^-3 s^-1]
  add_field<Computed>("hetfrz_deposition_nucleation_tend", scalar3d_mid,
                      frz_unit, grid_name);
}  // function set_grids ends

// ================================================================
//  INIT_BUFFERS
// ================================================================

void MAMAci::init_buffers(const ATMBufferManager &buffer_manager) {
  EKAT_REQUIRE_MSG(
      buffer_manager.allocated_bytes() >= requested_buffer_size_in_bytes(),
      "Error! Insufficient buffer size.\n");
  size_t used_mem =
      mam_coupling::init_buffer(buffer_manager, ncol_, nlev_, buffer_);
  EKAT_REQUIRE_MSG(
      used_mem == requested_buffer_size_in_bytes(),
      "Error! Used memory != requested memory for MAMMicrophysics.");
}  // function init_buffers ends

int MAMAci::get_len_temporary_views() {
  // tke_
  int work_len = 0;
  work_len += ncol_ * (nlev_ + 1);
  // ccn_
  work_len += ncol_ * nlev_ * mam4::ndrop::psat;
  // raercol_cw_ and raercol_
  work_len += 2 * ncol_ * mam4::ndrop::ncnst_tot * nlev_ * 2;
  // qqcw_fld_work_
  work_len += ncol_ * nlev_ * mam4::ndrop::ncnst_tot;
  // coltend_ & coltend_cw_
  work_len += 2 *  ncol_ * nlev_ * mam4::ndrop::ncnst_tot;
  // factnum_, nact_, mact_
  work_len += 3 * ncol_ * mam_coupling::num_aero_modes() * nlev_;
  // kvh_int_, w_sec_int_
  work_len += 2 * ncol_ * (nlev_ + 1);
  // state_q_work_
  work_len += ncol_ * nlev_ * mam4::aero_model::pcnst;
  return work_len;
}

void MAMAci::init_temporary_views() {
  auto work_ptr = (Real *)buffer_.temporary_views.data();
  tke_          = view_2d(work_ptr, ncol_, nlev_ + 1);
  work_ptr += ncol_ * (nlev_ + 1);
  // number conc of aerosols activated at supersat [#/m^3]
  // NOTE:  activation fraction fluxes are defined as
  // fluxn = [flux of activated aero. number into cloud[#/m^2/s]]
  //        / [aero. number conc. in updraft, just below cloudbase [#/m^3]]
  ccn_ = view_3d(work_ptr, ncol_, nlev_, mam4::ndrop::psat);
  work_ptr += ncol_ * nlev_ * mam4::ndrop::psat;

  raercol_cw_ = view_4d(work_ptr, ncol_, nlev_, 2, mam4::ndrop::ncnst_tot);
  work_ptr += raercol_cw_.size();
  raercol_ = view_4d(work_ptr, ncol_, nlev_, 2, mam4::ndrop::ncnst_tot);
  work_ptr += raercol_.size();

  qqcw_fld_work_ = view_3d(work_ptr, ncol_, mam4::ndrop::ncnst_tot, nlev_);
  work_ptr += qqcw_fld_work_.size();

  // column tendency for diagnostic output
  coltend_ = view_3d(work_ptr, ncol_, mam4::ndrop::ncnst_tot, nlev_);
  work_ptr += coltend_.size();
  // column tendency
  coltend_cw_ = view_3d(work_ptr, ncol_, mam4::ndrop::ncnst_tot, nlev_);
  work_ptr += coltend_cw_.size();

  // activation fraction for aerosol number [fraction]
  // Kokkos::resize(factnum_, ncol_, num_aero_modes, nlev_);
  factnum_ = view_3d(work_ptr, ncol_, mam_coupling::num_aero_modes(), nlev_);
  work_ptr += ncol_ * mam_coupling::num_aero_modes() * nlev_;

  // nact : fractional aero. number activation rate [/s]
  // Kokkos::resize(nact_, ncol_, nlev_, mam_coupling::num_aero_modes());
  nact_ = view_3d(work_ptr, ncol_, nlev_, mam_coupling::num_aero_modes());
  work_ptr += ncol_ * nlev_ * mam_coupling::num_aero_modes();

  // mact : fractional aero. mass activation rate [/s]
  // Kokkos::resize(mact_, ncol_, nlev_, mam_coupling::num_aero_modes());
  mact_ = view_3d(work_ptr, ncol_, nlev_, mam_coupling::num_aero_modes());
  work_ptr += ncol_ * nlev_ * mam_coupling::num_aero_modes();
  // Eddy diffusivity of heat at the interfaces
  // Kokkos::resize(kvh_int_, ncol_, nlev_ + 1);
  kvh_int_ = view_2d(work_ptr, ncol_, nlev_ + 1);
  work_ptr += ncol_ * (nlev_ + 1);

  // Vertical velocity variance at the interfaces
  // Kokkos::resize(w_sec_int_, ncol_, nlev_ + 1);
  w_sec_int_ = view_2d(work_ptr, ncol_, nlev_ + 1);
  work_ptr += ncol_ * (nlev_ + 1);
  // state_q_work_ =
  //     view_3d("state_q_work_", ncol_, nlev_, mam4::aero_model::pcnst);
  state_q_work_ = view_3d(work_ptr, ncol_, nlev_, mam4::aero_model::pcnst);
  work_ptr += ncol_ * nlev_ * mam4::aero_model::pcnst;

  /// error check
  // NOTE: workspace_provided can be larger than workspace_used, but let's try
  // to use the minimum amount of memory
  const int workspace_used     = work_ptr - buffer_.temporary_views.data();
  const int workspace_provided = buffer_.temporary_views.extent(0);
  EKAT_REQUIRE_MSG(workspace_used == workspace_provided,
                   "Error: workspace_used (" + std::to_string(workspace_used) +
                       ") and workspace_provided (" +
                       std::to_string(workspace_provided) +
                       ") should be equal. \n");
}
// ================================================================
//  INITIALIZE_IMPL
// ================================================================
void MAMAci::initialize_impl(const RunType run_type) {
  // ------------------------------------------------------------------------
  // ## Runtime options
  // ------------------------------------------------------------------------
  // Check the interval values for the following fields used by this interface.
  // NOTE: We do not include aerosol and gas species, e.g., soa_a1, num_a1,
  // because we automatically added these fields.
  std::map<std::string, std::pair<Real, Real>> ranges_aci = {
      // aci compute
      {"ni_activated", {-1e100, 1e100}},                     // FIXME
      {"nc_nuceat_tend", {-1e100, 1e100}},                   // FIXME
      {"nsource", {-1e10, 1e10}},                            // FIXME
      {"ndropmix", {-1e10, 1e10}},                           // FIXME
#ifdef MAM4XX_EVAL_DIAGNOSTICS
      {"ndrop_nsubmix", {0, detail::max_exact_ndrop_nsubmix_aggregate}},
      {"ndrop_sum_nsubmix", {0, detail::max_exact_ndrop_nsubmix_aggregate}},
      {"ndrop_max_nsubmix", {0, detail::max_exact_ndrop_nsubmix_aggregate}},
#endif
      {"nc_inp_to_aci", {-1e10, 1e10}},                      // FIXME
      {"ccn_0p02", {-1e10, 1e10}},                           // FIXME
      {"ccn_0p05", {-1e10, 1e10}},                           // FIXME
      {"ccn_0p1", {-1e10, 1e10}},                            // FIXME
      {"ccn_0p2", {-1e10, 1e10}},                            // FIXME
      {"ccn_0p5", {-1e10, 1e10}},                            // FIXME
      {"ccn_1p0", {-1e10, 1e10}},                            // FIXME
      {"hetfrz_immersion_nucleation_tend", {-1e10, 1e10}},   // FIXME
      {"hetfrz_contact_nucleation_tend", {-1e10, 1e10}},     // FIXME
      {"hetfrz_deposition_nucleation_tend", {-1e10, 1e10}},  // FIXME
      // aci required
      {"w_variance", {-1e10, 1e10}},        // FIXME
      {"cldfrac_liq", {-1e10, 1e10}},       // FIXME
      {"cldfrac_liq_prev", {-1e10, 1e10}},  // FIXME
      {"eddy_diff_heat", {-1e10, 1e10}},    // FIXME
      {"dgnum", {-1e10, 1e10}},             // FIXME
  };

  for (const auto name : detail::NdropMixingDiagnostics::names)
    ranges_aci[name] = {0, detail::NdropMixingDiagnostics::max_exact};
  set_ranges_process(ranges_aci);
  add_interval_checks();
  wsubmin_                  = m_params.get<double>("wsubmin");
  enable_aero_vertical_mix_ = m_params.get<bool>("enable_aero_vertical_mix");
  top_lev_                  = m_params.get<int>("top_level_mam4xx");

  // ------------------------------------------------------------------------
  // Input fields read in from IC file, namelist or other processes
  // ------------------------------------------------------------------------
  w_sec_mid_    = get_field_in("w_variance").get_view<const Real **>();
  dgnum_        = get_field_in("dgnum").get_view<const Real ***>();
  liqcldf_      = get_field_in("cldfrac_liq").get_view<const Real **>();
  liqcldf_prev_ = get_field_in("cldfrac_liq_prev").get_view<const Real **>();
  kvh_mid_      = get_field_in("eddy_diff_heat").get_view<const Real **>();

  populate_wet_atm(wet_atm_, buffer_);
  populate_dry_atm(dry_atm_, buffer_);

  // ------------------------------------------------------------------------
  // Output fields to be used by other processes
  // ------------------------------------------------------------------------
  // ice nucleation output
  naai_ = get_field_out("ni_activated").get_view<Real **>();

  // droplet activation output
  tendnd_ = get_field_out("nc_nuceat_tend").get_view<Real **>();

  // interstitial and cloudborne aerosol tracers of interest: mass (q) and
  // number (n) mixing ratios
  // It populates wet_aero struct (wet_aero_) with:
  // interstitial aerosol, e.g., soa_a_1
  populate_interstitial_wet_aero(wet_aero_);
  // gases, e.g., O3
  populate_gases_wet_aero(wet_aero_);
  // cloudborne aerosol, e.g., soa_c_1
  populate_cloudborne_wet_aero(wet_aero_);
  // It populates dry_aero struct (dry_aero_) with:
  // interstitial aerosol, e.g., soa_a_1
  populate_interstitial_dry_aero(dry_aero_, buffer_);
  // gases, e.g., O3
  populate_gases_dry_aero(dry_aero_, buffer_);
  // cloudborne aerosol, e.g., soa_c_1
  populate_cloudborne_dry_aero(dry_aero_, buffer_);

  // hetrozenous freezing outputs
  hetfrz_immersion_nucleation_tend_ =
      get_field_out("hetfrz_immersion_nucleation_tend").get_view<Real **>();
  hetfrz_contact_nucleation_tend_ =
      get_field_out("hetfrz_contact_nucleation_tend").get_view<Real **>();
  hetfrz_deposition_nucleation_tend_ =
      get_field_out("hetfrz_deposition_nucleation_tend").get_view<Real **>();

  //---------------------------------------------------------------------------------
  // Allocate memory for the class members
  // (Kokkos::resize only works on host to allocates memory)
  //---------------------------------------------------------------------------------
  set_field_w_scratch_buffer(rho_, buffer_, true);
  set_field_w_scratch_buffer(w0_, buffer_, true);
  set_field_w_scratch_buffer(wsub_, buffer_, true);
  set_field_w_scratch_buffer(wsubice_, buffer_, true);
  set_field_w_scratch_buffer(wsig_, buffer_, true);
  // NOTE: w2_ is not used.
  //  set_field_w_scratch_buffer(w2_, buffer_, true);
  set_field_w_scratch_buffer(cloud_frac_, buffer_, true);
  set_field_w_scratch_buffer(cloud_frac_prev_, buffer_, true);
  set_field_w_scratch_buffer(aitken_dry_dia_, buffer_, true);
  set_field_w_scratch_buffer(rpdel_, buffer_, true);

  //---------------------------------------------------------------------------------
  // Diagnotics variables from the ice nucleation scheme
  //---------------------------------------------------------------------------------

  // number conc of ice nuclei due to heterogeneous freezing [1/m3]
  set_field_w_scratch_buffer(nihf_, buffer_, true);

  // number conc of ice nuclei due to immersionfreezing (hetero nuc) [1/m3]
  set_field_w_scratch_buffer(niim_, buffer_, true);

  // number conc of ice nuclei due to deposition nucleation (hetero nuc)[1/m3]
  set_field_w_scratch_buffer(nidep_, buffer_, true);

  // number conc of ice nuclei due to meyers deposition [1/m3]
  set_field_w_scratch_buffer(nimey_, buffer_, true);

  // number of activated aerosol for ice nucleation(homogeneous frz only)[#/kg]
  set_field_w_scratch_buffer(naai_hom_, buffer_, true);

  //---------------------------------------------------------------------------------
  // Diagnotics variables from the droplet activation scheme
  //---------------------------------------------------------------------------------

  // cloud droplet number mixing ratio [#/kg]
  set_field_w_scratch_buffer(qcld_, buffer_, true);

  // column-integrated droplet number [#/m2]
  set_field_w_scratch_buffer(ndropcol_, buffer_, true);

  init_temporary_views();

  // droplet number mixing ratio tendency due to mixing [#/kg/s]
  // Kokkos::resize(ndropmix_, ncol_, nlev_);
  // Temporarily output ndropmix_
  ndropmix_ = get_field_out("ndropmix").get_view<Real **>();

  // droplet number mixing ratio source tendency [#/kg/s]
  // Kokkos::resize(nsource_, ncol_, nlev_);
  // Temporarily output nsource_
  nsource_ = get_field_out("nsource").get_view<Real **>();

  // Temporarily output nc_inp_to_aci_
  nc_inp_to_aci_ = get_field_out("nc_inp_to_aci").get_view<Real **>();

  for (int i = 0; i < detail::NdropMixingDiagnostics::size; ++i) {
    auto &field = mixing_diagnostics_.fields[i];
    field = get_field_out(detail::NdropMixingDiagnostics::names[i]).get_view<Real *>();
    Kokkos::deep_copy(field, Real(0));
  }
  reset_ndrop_accumulators_ = true;

  // The implicit workspace exists only when an implicit integrator runs.
  if(mixing_options_.integrator !=
     mam4::ndrop::MixingIntegrator::ForwardEuler) {
    constexpr int ncnst = mam4::ndrop::ncnst_tot;
    constexpr int nfam  = 2 * mam4::AeroConfig::num_modes();
    mixing_rhs_cloud_ = view_3d("mixing_rhs_cloud", ncol_, nlev_, ncnst + 1);
    mixing_rhs_inter_ = view_3d("mixing_rhs_inter", ncol_, nlev_, ncnst);
    mixing_rhs_drop_  = view_3d("mixing_rhs_drop", ncol_, nlev_, 1);
    mixing_dl_        = view_2d("mixing_dl", ncol_, nlev_);
    mixing_d_         = view_2d("mixing_d", ncol_, nlev_);
    mixing_du_        = view_2d("mixing_du", ncol_, nlev_);
    mixing_be_factor_ = view_4d("mixing_be_factor", ncol_, nlev_, nfam, 4);
  }

#ifdef MAM4XX_EVAL_DIAGNOSTICS
  ndrop_nsubmix_ = get_field_out("ndrop_nsubmix").get_view<Real *>();
  ndrop_sum_nsubmix_ =
      get_field_out("ndrop_sum_nsubmix").get_view<Real *>();
  ndrop_max_nsubmix_ =
      get_field_out("ndrop_max_nsubmix").get_view<Real *>();
  Kokkos::deep_copy(ndrop_nsubmix_, Real(0));
  Kokkos::deep_copy(ndrop_sum_nsubmix_, Real(0));
  Kokkos::deep_copy(ndrop_max_nsubmix_, Real(0));
#endif

  // FIXME: [TEMPORARY] remove the following ccn outputs
  ccn_0p02_ = get_field_out("ccn_0p02").get_view<Real **>();
  ccn_0p05_ = get_field_out("ccn_0p05").get_view<Real **>();
  ccn_0p1_  = get_field_out("ccn_0p1").get_view<Real **>();
  ccn_0p2_  = get_field_out("ccn_0p2").get_view<Real **>();
  ccn_0p5_  = get_field_out("ccn_0p5").get_view<Real **>();
  ccn_1p0_  = get_field_out("ccn_1p0").get_view<Real **>();

  // subgrid vertical velocity [m/s]
  set_field_w_scratch_buffer(wtke_, buffer_, true);

  // NOTE: If we use buffer_ to initialize dropmixnuc_scratch_mem_,
  //  we must reset these values to zero each time run_impl is called.
  for(int i = 0; i < dropmix_scratch_; ++i) {
    dropmixnuc_scratch_mem_[i] =
        view_2d("dropmixnuc_scratch_mem_", ncol_, nlev_);
  }
  // NOTE: If we use buffer_ to initialize ptend_q_,
  //  we must reset these values to zero each time run_impl is called.
  ptend_q_ = view_3d("ptend_q_", ncol_, mam4::aero_model::pcnst, nlev_);

  //---------------------------------------------------------------------------------
  // Diagnotics variables from the hetrozenous ice nucleation scheme
  //---------------------------------------------------------------------------------
  // NOTE: If we use buffer_ to initialize diagnostic_scratch_,
  // we must reset these values to zero each time run_impl is called.
  diagnostic_scratch_ = view_3d("diagnostic_scratch_", ncol_, mam4::Diagnostics::number_of_hetfrz_diag, nlev_);
  //---------------------------------------------------------------------------------
  // Initialize the processes
  //---------------------------------------------------------------------------------

  mam4::AeroConfig aero_config;
  // configure the nucleation parameterization
  mam4::NucleateIce::Config nucleate_ice_config;
  nucleate_ice_.init(aero_config, nucleate_ice_config);

  // configure the heterogeneous freezing parameterization
  mam4::Hetfrz::Config hetfrz_config;
  hetfrz_.init(aero_config, hetfrz_config);

  //---------------------------------------------------------------------------------
  // Setup preprocessing and post processing
  //---------------------------------------------------------------------------------
  // set up our preprocess  and postprocess functors
  preprocess_.initialize(ncol_, nlev_, wet_atm_, wet_aero_, dry_atm_,
                         dry_aero_);

}  // end function initialize_impl

// ================================================================
//  RUN_IMPL
// ================================================================
void MAMAci::run_impl(const double dt) {
  using TPF = ekat::TeamPolicyFactory<KT::ExeSpace>;

  const auto scan_policy = TPF::get_thread_range_parallel_scan_team_policy(ncol_, nlev_);

  // preprocess input -- needs a scan for the calculation of local derivied
  // quantities
  Kokkos::parallel_for("preprocess", scan_policy, preprocess_);

  Kokkos::fence();

  mam4::ThreadTeamPolicy team_policy(ncol_, Kokkos::AUTO);

  // FIXME: Temporary assignment of nc
  mam_coupling::copy_view_lev_slice(team_policy, wet_atm_.nc, nlev_,  // inputs
                                    nc_inp_to_aci_);                  // output

  compute_w0_and_rho(ncol_, dry_atm_, top_lev_, nlev_,
                     // output
                     w0_, rho_);

  compute_tke_at_interfaces(team_policy, w_sec_mid_, wet_atm_.dz, nlev_,
                            w_sec_int_,
                            // output
                            tke_);

  Kokkos::fence();  // wait for tke_ to be computed.
  compute_subgrid_scale_velocities(ncol_, tke_, wsubmin_, top_lev_, nlev_,
                                   // output
                                   wsub_, wsubice_, wsig_);

  // We need dry diameter for only aitken mode
  Kokkos::deep_copy(
      aitken_dry_dia_,
      ekat::subview_1(dgnum_, static_cast<int>(mam4::ModeIndex::Aitken)));

  Kokkos::fence();  // wait for aitken_dry_dia_ to be copied.

  //  Compute Ice nucleation
  //  NOTE: The Fortran version uses "ast" for cloud fraction which is
  //  equivalent to "cldfrac_tot" in FM. It is part of the "dry_atm_" struct
  compute_nucleate_ice_tendencies(
      nucleate_ice_, team_policy, wet_atm_, dry_atm_, dry_aero_, wsubice_,
      aitken_dry_dia_, nlev_, dt,
      // output
      nihf_, niim_, nidep_, nimey_, naai_hom_,
      // ## output to be used by the other processes ##
      naai_);

  // Compute cloud fractions based on cloud threshold
  store_liquid_cloud_fraction(ncol_, dry_atm_, liqcldf_, liqcldf_prev_,
                              top_lev_, nlev_,
                              // output
                              cloud_frac_, cloud_frac_prev_);

  mam_coupling::compute_recipical_pseudo_density(team_policy, dry_atm_.p_del,
                                                 nlev_,
                                                 // output
                                                 rpdel_);

  Kokkos::fence();  // wait for rpdel_ to be computed.

  //  Compute activated CCN number tendency (tendnd_) and updated
  //  cloud borne aerosols (stored in a work array) and interstitial
  //  aerosols tendencies
  Kokkos::deep_copy(ccn_, 0.0);
  call_function_dropmixnuc(
      team_policy, dt, wet_atm_, dry_atm_, rpdel_, kvh_mid_, kvh_int_, wsub_, cloud_frac_,
      cloud_frac_prev_, dry_aero_, nlev_, top_lev_, enable_aero_vertical_mix_,
      mixing_options_,
      // output
      coltend_, coltend_cw_, qcld_, ndropcol_, ndropmix_, nsource_, wtke_, ccn_,
      mixing_diagnostics_, reset_ndrop_accumulators_,
#ifdef MAM4XX_EVAL_DIAGNOSTICS
      ndrop_nsubmix_, ndrop_sum_nsubmix_, ndrop_max_nsubmix_,
#endif
      // ## output to be used by the other processes ##
      qqcw_fld_work_, ptend_q_, factnum_, tendnd_,
      // work arrays
      raercol_cw_, raercol_, state_q_work_, nact_, mact_,
      dropmixnuc_scratch_mem_, mixing_rhs_cloud_, mixing_rhs_inter_,
      mixing_rhs_drop_, mixing_dl_, mixing_d_, mixing_du_, mixing_be_factor_);
  Kokkos::fence();  // wait for ptend_q_ to be computed.

  Kokkos::deep_copy(ccn_0p02_,
                    Kokkos::subview(ccn_, Kokkos::ALL(), Kokkos::ALL(), 0));
  Kokkos::deep_copy(ccn_0p05_,
                    Kokkos::subview(ccn_, Kokkos::ALL(), Kokkos::ALL(), 1));
  Kokkos::deep_copy(ccn_0p1_,
                    Kokkos::subview(ccn_, Kokkos::ALL(), Kokkos::ALL(), 2));
  Kokkos::deep_copy(ccn_0p2_,
                    Kokkos::subview(ccn_, Kokkos::ALL(), Kokkos::ALL(), 3));
  Kokkos::deep_copy(ccn_0p5_,
                    Kokkos::subview(ccn_, Kokkos::ALL(), Kokkos::ALL(), 4));
  Kokkos::deep_copy(ccn_1p0_,
                    Kokkos::subview(ccn_, Kokkos::ALL(), Kokkos::ALL(), 5));

  //---------------------------------------------------------------------------
  //  NOTE: DO NOT UPDATE cloud borne aerosols using the qqcw_fld_work_ array
  //  at this point as heterozenous freezing needs to use cloud borne aerosols
  //  before they are changed by the droplet activation (dropmixnuc) process.
  //---------------------------------------------------------------------------

  // Compute hetrozenous freezing
  call_hetfrz_compute_tendencies(
      team_policy, hetfrz_, wet_atm_, dry_atm_, dry_aero_, factnum_, dt, nlev_,
      // ## output to be used by the other processes ##
      hetfrz_immersion_nucleation_tend_, hetfrz_contact_nucleation_tend_,
      hetfrz_deposition_nucleation_tend_,
      // work arrays
      diagnostic_scratch_);

  //---------------------------------------------------------------
  // Now update interstitial and cloud borne aerosols
  //---------------------------------------------------------------

  // Update cloud borne aerosols
  update_cloud_borne_aerosols(qqcw_fld_work_,
                              // output
                              dry_aero_);

  // Update interstitial aerosols using tendencies
  update_interstitial_aerosols(ncol_, ptend_q_, nlev_, dt,
                               // output
                               dry_aero_);

  // call post processing to convert dry mixing ratios to wet mixing ratios

  post_process(wet_aero_, dry_aero_, dry_atm_);
  Kokkos::fence();  // wait before returning to calling function
  // A parent group updates timestamps only on its final subcycle.
  reset_ndrop_accumulators_ =
      do_update_time_stamp() && get_subcycle_iter() == get_num_subcycles() - 1;
}

}  // namespace scream
