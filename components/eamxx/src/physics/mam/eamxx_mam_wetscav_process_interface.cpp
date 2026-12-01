#include "physics/mam/eamxx_mam_wetscav_process_interface.hpp"

// ZM convective tracer transport helpers (empty unless EAMXX_HAS_ZM)
#include "physics/mam/eamxx_mam_wetscav_functions.hpp"

#include <ekat_team_policy_utils.hpp>

/*
-----------------------------------------------------------------
NOTES:
1. We should connect surface fluxes and add code to update the fluxes
2. Identify diagnostic variables and remove them from FM
3. Add assert statements to check output ranges
*/

namespace scream
{

// =========================================================================================
MAMWetscav::MAMWetscav(const ekat::Comm &comm, const ekat::ParameterList &params)
 : MAMGenericInterface(comm, params)
{
  /* Anything that can be initialized without grid information can be
   * initialized here. Like universal constants, mam wetscav options.
   */
  check_fields_intervals_          = m_params.get<bool>("create_fields_interval_checks", false);
  scav_fraction_in_cloud_strat_    = m_params.get<Real>("scav_fraction_in_cloud_strat", 1.00);
  scav_fraction_in_cloud_conv_     = m_params.get<Real>("scav_fraction_in_cloud_conv", 0.00);
  scav_fraction_below_cloud_strat_ = m_params.get<Real>("scav_fraction_below_cloud_strat", 0.03);
  activation_fraction_in_cloud_conv_ =
      m_params.get<Real>("activation_fraction_in_cloud_conv", 0.40);
  convproc_do_aer_ = m_params.get<bool>("convproc_do_aer", false);
  convproc_do_gas_ = m_params.get<bool>("convproc_do_gas", false);
  convective_flags_.disable_convective_transport =
      m_params.get<bool>("disable_convective_transport", false);
  convective_flags_.disable_convective_incloud_wetdep =
      m_params.get<bool>("disable_convective_incloud_wetdep", false);
  convective_flags_.disable_convective_belowcloud_scav =
      m_params.get<bool>("disable_convective_belowcloud_scav", false);
  do_convproc_ = convproc_do_aer_ || convproc_do_gas_;
  zm_tracer_transport_ = m_params.get<bool>("zm_tracer_transport", false);
  zm_tracer_transport_is_dry_ =
      m_params.get<bool>("zm_tracer_transport_is_dry", true);
#ifndef EAMXX_HAS_ZM
  EKAT_REQUIRE_MSG(!zm_tracer_transport_,
                   "Error! mam4_wetscav: zm_tracer_transport=true requires the ZM "
                   "deep convection library (EAMXX_HAS_ZM), which is not built.\n");
#endif
  // Error if both convproc_do_gas and zm_tracer_transport are enabled
  EKAT_REQUIRE_MSG(!(convproc_do_gas_ && zm_tracer_transport_),
                   "Error! mam4_wetscav: convproc_do_gas and zm_tracer_transport cannot "
                   "both be true. These are mutually exclusive methods for processing gases "
                   "in deep convection. Choose one:\n"
                   "  - convproc_do_gas=true (zm_tracer_transport=false): Use convproc for gas scavenging\n"
                   "  - zm_tracer_transport=true (convproc_do_gas=false): Use ZM tracer transport\n");
}

// ================================================================
//  SET_GRIDS
// ================================================================
void
MAMWetscav::create_requests()
{
  using namespace ekat::units;
  using namespace ShortFieldTagsNames;

  grid_                 = m_grids_manager->get_grid("physics");
  const auto &grid_name = grid_->name();

  ncol_                = grid_->get_num_local_dofs();      // Number of columns on this rank
  nlev_                = grid_->get_num_vertical_levels(); // Number of levels per column
  len_temporary_views_ = get_len_temporary_views();
  buffer_.set_len_temporary_views(len_temporary_views_);
  buffer_.set_num_scratch(num_2d_scratch_);

  const int nmodes    = mam4::AeroConfig::num_modes(); // Number of modes
  constexpr int pcnst = mam4::aero_model::pcnst;

  // layout for 3D (2d horiz X 1d vertical) variables at level
  // midpoints/interfaces
  FieldLayout scalar3d_mid = grid_->get_3d_scalar_layout(LEV);
  FieldLayout scalar3d_int = grid_->get_3d_scalar_layout(ILEV);

  // layout for 2D (1d horiz X 1d vertical) variables
  FieldLayout scalar2d = grid_->get_2d_scalar_layout();

  // layout for 3D (ncol, nmodes, nlevs)
  FieldLayout scalar3d_mid_nmodes =
      grid_->get_3d_vector_layout(LEV, nmodes, mam_coupling::num_modes_tag_name());

  // layout for 2D (ncol, pcnst)
  FieldLayout scalar2d_pcnst = grid_->get_2d_vector_layout(pcnst, "num_phys_constituents");

  // layout for 3D (ncol, pcnst, nlevs)
  FieldLayout scalar3d_mid_pcnst =
      grid_->get_3d_vector_layout(LEV, pcnst, "num_phys_constituents");

  // --------------------------------------------------------------------------
  // These variables are "required" or pure inputs for the process
  // --------------------------------------------------------------------------

  // ----------- Atmospheric quantities -------------
  // Specific humidity [kg/kg]
  add_tracers_wet_atm();
  add_fields_dry_atm();

  // cloud liquid number mixing ratio [1/kg]
  auto n_unit = 1 / kg; // units of number mixing ratios of tracers
  add_tracer<Required>("nc", grid_, n_unit);

  static constexpr auto m2 = m * m;
  static constexpr auto s2 = s * s;

  // Surface geopotential [m2/s2]
  add_field<Required>("phis", scalar2d, m2 / s2, grid_name);
  add_field<Required>("pseudo_density_dry", scalar3d_mid, Pa, grid_name);


  //----------- Variables from microphysics scheme -------------

  // Evaporation from stratiform rain [kg/kg/s]
  add_field<Required>("nevapr", scalar3d_mid, kg / kg / s, grid_name);

  // Stratiform rain production rate [kg/kg/s]
  add_field<Required>("precip_total_tend", scalar3d_mid, kg / kg / s, grid_name);

  //----------- Variables from macrophysics scheme -------------

  // Total cloud fraction [fraction]
  add_field<Required>("cldfrac_liq", scalar3d_mid, none, grid_name);

  // Common ZM fields needed for both convection processing and tracer transport
  if(do_convproc_ || zm_tracer_transport_) {
    // Cloud top and base indices from ZM deep convection
    add_field<Required>("zm_cldtop_klev", scalar2d, none, grid_name);   // Cloud top level index
    add_field<Required>("zm_msemax_klev", scalar2d, none, grid_name);   // Cloud base level index
    add_field<Required>("zm_activity", scalar2d, none, grid_name);      // Deep convection activity flag (1/0)
    
    // Convective mass fluxes and entrainment/detrainment rates
    add_field<Required>("zm_entr_up", scalar3d_mid, 1 / s, grid_name);  // Updraft entrainment rate
    add_field<Required>("zm_detr_up", scalar3d_mid, 1 / s, grid_name);  // Updraft detrainment rate
    add_field<Required>("zm_entr_dn", scalar3d_mid, 1 / s, grid_name);  // Downdraft entrainment rate
  }

  // Convection processing fields - only add if enabled
  if(do_convproc_) {
    //----------- Variables from ZM deep convection scheme -------------
    // Deep convection cloud water detrainment [kg/kg/s]
    add_field<Required>("zm_detr_qc", scalar3d_mid, kg / kg / s, grid_name);
    add_field<Required>("zm_detr_qi", scalar3d_mid, kg / kg / s, grid_name);

    // Fields for deep convective precipitation coupling with MAM wetscav
    // Rain production rate from deep convection [kg/kg/s]
    add_field<Required>("zm_rain_prod", scalar3d_mid, kg / kg / s, grid_name);
    // In-cloud liquid water mixing ratio from deep convection [kg/kg]
    add_field<Required>("zm_icw_liq", scalar3d_mid, kg / kg, grid_name);
    // Convective mass flux at interfaces — used to derive deep conv cloud fraction
    add_field<Required>("zm_mass_flux_int", scalar3d_int, kg / m2 / s, grid_name);
    // Evaporation tendency from deep convective precipitation [kg/kg/s]
    add_field<Required>("evap_dq_out", scalar3d_mid, kg / kg / s, grid_name);
  }

  // ZM convective tracer transport fields - only add if enabled
  if(zm_tracer_transport_) {
    // Updraft and downdraft mass fluxes [kg/m2/s]
    add_field<Required>("zm_mflx_up", scalar3d_mid, kg / m2 / s, grid_name);
    add_field<Required>("zm_mflx_dn", scalar3d_mid, kg / m2 / s, grid_name);
  }

  // ---------------------------------------------------------------------
  // These variables are "updated" or inputs/outputs for the process
  // ---------------------------------------------------------------------
  // FIXME: we have not added code to update the surface fluxes.
  // -- surface fluxes (input/outpts) for the coupler's cam_out data struture
  // for the land model

  // Wet deposition of hydrophilic black carbon [kg/m2/s]
  add_field<Updated>("wetdep_hydrophilic_bc", scalar3d_mid, kg / m2 / s, grid_name);

  // Dry deposition of hydrophilic black carbon [kg/m2/s]
  add_field<Updated>("drydep_hydrophilic_bc", scalar3d_mid, kg / m2 / s, grid_name);

  // Wet deposition of hydrophilic organic carbon [kg/m2/s]
  add_field<Updated>("wetdep_hydrophilic_oc", scalar3d_mid, kg / m2 / s, grid_name);

  // Dry deposition of hydrophilic organic carbon [kg/m2/s]
  add_field<Updated>("drydep_hydrophilic_oc", scalar3d_mid, kg / m2 / s, grid_name);

  // Wet deposition of dust (bin1) [kg/m2/s]
  add_field<Updated>("wetdep_dust_bin1", scalar3d_mid, kg / m2 / s, grid_name);

  // Wet deposition of dust (bin2) [kg/m2/s]
  add_field<Updated>("wetdep_dust_bin2", scalar3d_mid, kg / m2 / s, grid_name);

  // Wet deposition of dust (bin3) [kg/m2/s]
  add_field<Updated>("wetdep_dust_bin3", scalar3d_mid, kg / m2 / s, grid_name);

  // Wet deposition of dust (bin4) [kg/m2/s]
  add_field<Updated>("wetdep_dust_bin4", scalar3d_mid, kg / m2 / s, grid_name);

  // Interstitial and cloudborne aerosol tracers of interest: mass (q) and
  // number (n) mixing ratios

  // NOTE: Interstitial aerosols are updated in the interface using the
  // "tendencies" from the wetscavenging process
  // add tracers, e.g., num_a1, soa_a1
  add_tracers_interstitial_aerosol();
  // add tracer gases, e.g., O3
  add_tracers_gases();
  // add fields e.g., num_c1, soa_c1
  add_fields_cloudborne_aerosol();

  // -------------------------------------------------------------
  // These variables are "Computed" or outputs for the process
  // -------------------------------------------------------------
  static constexpr auto m3 = m * m * m;

  // Aerosol dry particle diameter [m]
  add_field<Computed>("dgnum", scalar3d_mid_nmodes, m, grid_name);

  // Wet aerosol density [kg/m3]
  add_field<Computed>("wetdens", scalar3d_mid_nmodes, kg / m3, grid_name);

  // Aerosol water [kg/kg]
  add_field<Computed>("qaerwat", scalar3d_mid_nmodes, kg / kg, grid_name);

  // Wet aerosol diameter [m]
  add_field<Computed>("dgnumwet", scalar3d_mid_nmodes, m, grid_name);

  // Fraction of transported species that are insoluble [fraction]
  add_field<Computed>("fracis", scalar3d_mid, none, grid_name);

  // Aerosol wet deposition (interstitial) [kg/m2/s]
  add_field<Computed>("aerdepwetis", scalar2d_pcnst, kg / m2 / s, grid_name);

  // Aerosol wet deposition (cloud water) [kg/m2/s]
  add_field<Computed>("aerdepwetcw", scalar2d_pcnst, kg / m2 / s, grid_name);

  // Aerosol wet deposition from convective processing (interstitial) [kg/m2/s]
  add_field<Computed>("aerdepwetis_convproc", scalar2d_pcnst, kg / m2 / s, grid_name);

  // Contributions to the interstitial tendency [kg/kg/s, or #/kg/s for number]
  // (diagnostics for the disable_convective_* switches):
  // convective transport (net flux) in convproc
  add_field<Computed>("conv_transport_tend", scalar3d_mid_pcnst, kg / kg / s, grid_name);
  // in-cloud (in-updraft) wet removal in convproc
  add_field<Computed>("conv_incloud_wetdep_tend", scalar3d_mid_pcnst, kg / kg / s, grid_name);
  // scavenging by convective rain in wetdep
  add_field<Computed>("conv_belowcloud_scav_tend", scalar3d_mid_pcnst, kg / kg / s, grid_name);
}

// ================================================================
//  INIT_BUFFERS
// ================================================================
// ON HOST, initializeѕ the Buffer type with sufficient memory to store
// intermediate (dry) quantities on the given number of columns with the given
// number of vertical levels. Returns the number of bytes allocated.
void
MAMWetscav::init_buffers(const ATMBufferManager &buffer_manager)
{
  EKAT_REQUIRE_MSG(
      buffer_manager.allocated_bytes() >= requested_buffer_size_in_bytes(),
      "Error! Insufficient buffer size.\n");
  size_t used_mem =
      mam_coupling::init_buffer(buffer_manager, ncol_, nlev_, buffer_);
  std::cout << "used_mem " << used_mem << "requested_buffer_size_in_bytes() "
            << requested_buffer_size_in_bytes() << "\n";
  EKAT_REQUIRE_MSG(used_mem == requested_buffer_size_in_bytes(),
                   "Error! Used memory != requested memory for MAMWetscav.");
}

int MAMWetscav::get_len_temporary_views() {
  const int work_len = mam4::wetdep::get_aero_model_wetdep_work_len() * ncol_;
  // Calculate work length for convection processing scratch arrays
  // Only allocate if convection processing is enabled
  const int work_convproc_len = do_convproc_ ? mam4::convproc::get_scratch1d_work_len(nlev_) * ncol_ : 0;
  // Work length for ZM convective tracer transport (only if enabled)
  const int work_zm_transport_len = zm_tracer_transport_ ? get_zm_transport_work_len() * ncol_ : 0;
  return work_len + work_convproc_len + work_zm_transport_len;
}

int MAMWetscav::get_zm_transport_work_len() const {
#ifdef EAMXX_HAS_ZM
  return zm_tracer_transport_work_len(nlev_);
#else
  return 0;
#endif
}

void MAMWetscav::init_temporary_views() {
  auto work_ptr = (Real *)buffer_.temporary_views.data();
  // Allocate work array
  const int work_len = mam4::wetdep::get_aero_model_wetdep_work_len();
  work_              = view_2d(work_ptr, ncol_, work_len);
  work_ptr += ncol_ * work_len;

  // Allocate separate work array for convection processing scratch1Dviews
  // Only allocate if convection processing is enabled
  if(do_convproc_) {
    const int work_convproc_len = mam4::convproc::get_scratch1d_work_len(nlev_);
    work_convproc_ = view_2d(work_ptr, ncol_, work_convproc_len);
    work_ptr += ncol_ * work_convproc_len;
  }

  // Allocate work array for ZM convective tracer transport
  if(zm_tracer_transport_) {
    const int work_zm_transport_len = get_zm_transport_work_len();
    zm_transport_work_ = view_2d(work_ptr, ncol_, work_zm_transport_len);
    work_ptr += ncol_ * work_zm_transport_len;
  }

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
void MAMWetscav::initialize_impl(const RunType run_type) {
  // Check the interval values for the following fields used by this interface.
  // NOTE: We do not include aerosol and gas species, e.g., soa_a1, num_a1,
  // because we automatically added these fields.
  const std::map<std::string, std::pair<Real, Real>> ranges_wetscav = {
      // wetscav
      {"drydep_hydrophilic_bc", {-1e10, 1e10}},  // FIXME
      {"drydep_hydrophilic_oc", {-1e10, 1e10}},  // FIXME
      {"wetdep_dust_bin1", {-1e10, 1e10}},       // FIXME
      {"wetdep_dust_bin2", {-1e10, 1e10}},       // FIXME
      {"wetdep_dust_bin3", {-1e10, 1e10}},       // FIXME
      {"wetdep_dust_bin4", {-1e10, 1e10}},       // FIXME
      {"wetdep_hydrophilic_bc", {-1e10, 1e10}},  // FIXME
      {"wetdep_hydrophilic_oc", {-1e10, 1e10}},  // FIXME
      {"precip_total_tend", {-1e10, 1e10}},      // FIXME
      {"aerdepwetcw", {-1e10, 1e10}},            // FIXME
      {"aerdepwetis", {-1e10, 1e10}},            // FIXME
      {"aerdepwetis_convproc", {-1e10, 1e10}},  // FIXME
      {"fracis", {-1e10, 1e10}},                 // FIXME
      {"qaerwat", {-1e10, 1e10}}                 // FIXME
  };

  set_ranges_process(ranges_wetscav);
  add_interval_checks();
  // ---------------------------------------------------------------
  // Input fields read in from IC file, namelist or other processes
  // ---------------------------------------------------------------

  populate_wet_atm(wet_atm_, buffer_);
  populate_dry_atm(dry_atm_, buffer_);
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

  dry_atm_.phis = get_field_in("phis").get_view<const Real *>();
  // NOTE: In populate_dry_atm we use cldfrac_tot
  dry_atm_.cldfrac = get_field_in("cldfrac_liq").get_view<const Real **>();

  //---------------------------------------------------------------------------------
  // Allocate memory
  //---------------------------------------------------------------------------------
  // Alllocate aerosol-related gas tendencies
  for(int g = 0; g < mam_coupling::num_aero_gases(); ++g) {
    set_field_w_scratch_buffer(dry_aero_tends_.gas_mmr[g], buffer_, true);
  }

  // Allocate aerosol state tendencies (interstitial aerosols only)
  for(int imode = 0; imode < mam_coupling::num_aero_modes(); ++imode) {
    set_field_w_scratch_buffer(dry_aero_tends_.int_aero_nmr[imode], buffer_,
                               true);

    for(int ispec = 0; ispec < mam_coupling::num_aero_species(); ++ispec) {
      set_field_w_scratch_buffer(dry_aero_tends_.int_aero_mmr[imode][ispec],
                                 buffer_, true);
    }
  }
  // Allocate work array
  init_temporary_views();
  isprx_ = int_view_2d("isprx", ncol_, nlev_);
  // Convective parameterization fields.
  // dp_frac_ is always allocated (derived from ZM mass flux when do_convproc_).
  // rprddp, icwmrdp, and evapcdp alias FM views directly when do_convproc_
  // is true; otherwise the zero-initialized placeholder views are used.
  // Shallow convection fields remain zero until a shallow convection scheme is available.
  // NOTE: These views are zero-initialized by Kokkos::View default construction.
  sh_frac_ = view_2d("sh_frac_", ncol_, nlev_);

  // Deep convective cloud fraction [fraction]
  dp_frac_ = view_2d("dp_frac_", ncol_, nlev_);

  // Evaporation rate of shallow convective precipitation >=0. [kg/kg/s]
  evapcsh_ = view_2d("evapcsh_", ncol_, nlev_);

  // Rain production, shallow convection [kg/kg/s]
  rprdsh_ = view_2d("rprdsh_", ncol_, nlev_);

  // In cloud water mixing ratio, shallow convection
  icwmrsh_ = view_2d("icwmrsh_", ncol_, nlev_);

  // Zero-placeholder views for deep conv fields when convproc is disabled.
  // When do_convproc_ is true, run_impl reads FM views directly instead.
  if(!do_convproc_) {
    rprddp_zero_  = view_2d("rprddp_zero",  ncol_, nlev_);
    icwmrdp_zero_ = view_2d("icwmrdp_zero", ncol_, nlev_);
    evapcdp_zero_ = view_2d("evapcdp_zero", ncol_, nlev_);
  }
  
  // Detraining cloud water from deep convection [kg/kg/s]
  // This will be computed from ZM scheme outputs: dlf = zm_detr_qc + zm_detr_qi
  dlf_ = view_2d("dlf_", ncol_, nlev_);

  // Temporary view for pressure thickness in mb (converted from Pa)
  dp_tmp_    = view_2d("dp_tmp", ncol_, nlev_);
  dpdry_tmp_ = view_2d("dpdry_tmp", ncol_, nlev_);
  
  calcsize_data_.initialize();
  // wetscav uses update_mmr=true;
  calcsize_data_.set_update_mmr(true);

  view_2d_host scavimptblvol_host("scavimptblvol_host",
                                  mam4::aero_model::nimptblgrow_total,
                                  mam4::AeroConfig::num_modes());
  view_2d_host scavimptblnum_host("scavimptblnum_host",
                                  mam4::aero_model::nimptblgrow_total,
                                  mam4::AeroConfig::num_modes());

  mam4::wetdep::init_scavimptbl(aero_config_, scavimptblvol_host, scavimptblnum_host);

  scavimptblnum_ = view_2d("scavimptblnum", mam4::aero_model::nimptblgrow_total,
                           mam4::AeroConfig::num_modes());
  scavimptblvol_ = view_2d("scavimptblvol", mam4::aero_model::nimptblgrow_total,
                           mam4::AeroConfig::num_modes());
  Kokkos::deep_copy(scavimptblnum_, scavimptblnum_host);
  Kokkos::deep_copy(scavimptblvol_, scavimptblvol_host);

  // Initialize ConvProc configuration for species classification and resuspension mapping
  // The default constructor initializes species_class and mmtoo_prevap_resusp arrays
  // with reference values from mam4xx/convproc.hpp
  convproc_config_ = mam4::ConvProc::Config();

  // Allocate and copy species_class and mmtoo_prevap_resusp to device for GPU kernels
  species_class_device_ = int_view_1d("species_class_device", mam4::aero_model::pcnst);
  mmtoo_prevap_resusp_device_ = int_view_1d("mmtoo_prevap_resusp_device", mam4::aero_model::pcnst);
  
  // Create host mirrors and copy data
  auto species_class_host = Kokkos::create_mirror_view(species_class_device_);
  auto mmtoo_prevap_resusp_host = Kokkos::create_mirror_view(mmtoo_prevap_resusp_device_);
  
  for(int i = 0; i < mam4::aero_model::pcnst; ++i) {
    species_class_host(i) = convproc_config_.species_class[i];
    mmtoo_prevap_resusp_host(i) = convproc_config_.mmtoo_prevap_resusp[i];
  }
  
  Kokkos::deep_copy(species_class_device_, species_class_host);
  Kokkos::deep_copy(mmtoo_prevap_resusp_device_, mmtoo_prevap_resusp_host);

#ifdef EAMXX_HAS_ZM
  if(do_convproc_ || zm_tracer_transport_) {
    constexpr int pcnst = mam4::aero_model::pcnst;
    // Build the doconvtran mask, mirroring EAM zm_conv_tend_2:
    //   lq = .not. cnst_is_convtran1, then species handled by convective
    //   processing (ma_convproc_intr inside aero_model_wetdep) are removed.
    // Only gases and interstitial aerosols live in the MAM state here;
    // undefined-class slots (qv, qc, qi, nc, ni, ...) are never transported.
    // This mask is needed whenever convproc is enabled, regardless of zm_tracer_transport.
    zm_doconvtran_ = Kokkos::View<bool *>("zm_doconvtran", pcnst);
    auto doconvtran_host = Kokkos::create_mirror_view(zm_doconvtran_);
    for(int m = 0; m < pcnst; ++m) {
      const int sc = convproc_config_.species_class[m];
      doconvtran_host(m) =
          (sc == mam4::ConvProc::species_class::gas && !convproc_do_gas_) ||
          (sc == mam4::ConvProc::species_class::aerosol && !convproc_do_aer_);
    }
    Kokkos::deep_copy(zm_doconvtran_, doconvtran_host);

    // Insoluble fraction of each tracer. EAM resets FRACIS to 1 every step and
    // only wetdepa_v2 overwrites it for aerosols; mam4xx does not return a
    // per-species fracis, so all transported tracers use 1 (no convective
    // scavenging during transport).
    zm_fracis_ = view_2d("zm_fracis", nlev_, pcnst);
    Kokkos::deep_copy(zm_fracis_, 1.0);

    if(zm_tracer_transport_) {
      // Workspace for the 10 internal (pcnst x nlev) arrays of zm_transport_tracer
      using TPF = ekat::TeamPolicyFactory<KT::ExeSpace>;
      const auto policy = TPF::get_default_team_policy(ncol_, nlev_);
      zm_wsm_ = std::make_shared<ZMF::WorkspaceManager>(pcnst * nlev_, 10, policy);
    }
  }
#endif
}

// ================================================================
//  RUN_IMPL
// ================================================================
void MAMWetscav::run_impl(const double dt) {
  using TPF = ekat::TeamPolicyFactory<KT::ExeSpace>;

  const auto scan_policy = TPF::get_thread_range_parallel_scan_team_policy(ncol_, nlev_);
  const auto policy = TPF::get_default_team_policy(ncol_, nlev_);

  // Making a local copy of 'nlev_' because we cannot use a member of a class
  // inside a parallel_for.
  const int nlev = nlev_;

  // preprocess input -- needs a scan for the calculation of all variables
  // needed by this process or setting up MAM4xx classes and their objects
  pre_process(wet_aero_, dry_aero_, wet_atm_, dry_atm_);
  Kokkos::fence();

  const mam_coupling::DryAtmosphere &dry_atm = dry_atm_;
  const mam_coupling::WetAtmosphere &wet_atm = wet_atm_;
  const auto &dry_aero                       = dry_aero_;
  const auto &work                           = work_;
  const auto &work_convproc                  = work_convproc_;
  const auto &isprx                          = isprx_;
  const auto &dry_aero_tends                 = dry_aero_tends_;

  // ---------------------------------------------------------------
  // These variables are "required" or pure inputs for the process
  // ---------------------------------------------------------------

  //----------- Variables from convective scheme -------------

  // Shallow convection fields remain zero for now (no shallow scheme in EAMxx).
  auto sh_frac = sh_frac_;

  // Deep convective cloud fraction [fraction]
  auto dp_frac = dp_frac_;

  // Evaporation rate of shallow convective precipitation >=0. [kg/kg/s]
  auto evapcsh = evapcsh_;

  // Rain production, shallow convection [kg/kg/s]
  auto rprdsh = rprdsh_;

  // In cloud water mixing ratio, shallow convection
  auto icwmrsh = icwmrsh_;

  // Detraining cld H20 from deep convection [kg/kg/s]
  auto dlf = dlf_;

  // Deep convection precipitation/cloud fields:
  // When do_convproc_ is true, rprddp, icwmrdp, and evapcdp alias FM views
  // directly (avoiding redundant copies). dp_frac is derived from mass flux.
  // When do_convproc_ is false, they are zero-initialized local views.
  // These are declared as const_view_2d since they are read-only downstream.
  const_view_2d rprddp;   // Rain production, deep convection [kg/kg/s]
  const_view_2d icwmrdp;  // In-cloud water mixing ratio, deep convection [kg/kg]
  const_view_2d evapcdp;  // Evaporation of deep convective precipitation [kg/kg/s]

  if(do_convproc_) {
    //----------- Deep convection fields from ZM scheme (aliased directly) ---
    // Rain production rate and in-cloud liquid water from ZM: use FM views
    // directly to avoid copying data into scratch views.
    rprddp  = get_field_in("zm_rain_prod").get_view<const Real **>();
    icwmrdp = get_field_in("zm_icw_liq").get_view<const Real **>();
    evapcdp = get_field_in("evap_dq_out").get_view<const Real **>();

    // Deep convection cloud water detrainment [kg/kg/s]
    // zm_detr_qc and zm_detr_qi are the liquid and ice detrainment tendencies from ZM
    // dlf = total cloud water detrainment (liquid + ice)
    auto zm_detr_qc_in = get_field_in("zm_detr_qc").get_view<const Real **>();
    auto zm_detr_qi_in = get_field_in("zm_detr_qi").get_view<const Real **>();

    // Compute total detrainment (dlf = zm_detr_qc + zm_detr_qi)
    Kokkos::parallel_for("compute_dlf", 
      policy, KOKKOS_LAMBDA(const ThreadTeam &team) {
        const int icol = team.league_rank();
        Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev), [&](int kk) {
          dlf(icol, kk) = zm_detr_qc_in(icol, kk) + zm_detr_qi_in(icol, kk);
        });
      });
    Kokkos::fence();

    // Deep convective cloud fraction derived from ZM convective mass flux.
    // Uses the EAM cloud_fraction.F90 formula:
    //   dp_frac = max(0, min(dp1*log(1 + dp2*cmfmc_deep), 0.60))
    // dp1=0.018, dp2=500.0 are E3SM v2 default tuning parameters.
    // mass_flux is on interface levels (nlev+1); use k+1 interface
    // (below mid-level k).  Since EAMxx has no shallow convection
    // yet, cmfmc_deep = total convective mass flux.
    constexpr Real dp1 = 0.018;
    constexpr Real dp2 = 500.0;
    constexpr Real one = 1.0;    

    //----------- Derive deep convective cloud fraction from ZM mass flux ---
    auto zm_mass_flux_int_in = get_field_in("zm_mass_flux_int").get_view<const Real **>();
    const Real zero=0.0;
    Kokkos::parallel_for("compute_dp_frac",
      policy, KOKKOS_LAMBDA(const ThreadTeam &team) {
        const int icol = team.league_rank();
        Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev), [&](int kk) {

          const int kp1 = kk + 1;  // interface index below mid-level kk
          const Real cmfmc_deep =
              Kokkos::max(zero, zm_mass_flux_int_in(icol, kp1));
          dp_frac(icol, kk) = Kokkos::max(
              zero, Kokkos::min(dp1 * Kokkos::log(one + dp2 * cmfmc_deep),
                               Real(0.60)));
        });
      });
    Kokkos::fence();
  } else {
    // When convective processing is disabled, use zero-initialized views
    // so that aero_model_wetdep receives zeros for all deep-conv fields.
    rprddp  = rprddp_zero_;
    icwmrdp = icwmrdp_zero_;
    evapcdp = evapcdp_zero_;
  }

  //----------- Variables from macrophysics scheme -------------
  // Total cloud fraction
  auto cldt = get_field_in("cldfrac_liq").get_view<const Real **>();

  //----------- Variables from microphysics scheme -------------

  // Evaporation from stratiform rain [kg/kg/s]
  auto nevapr = get_field_in("nevapr").get_view<const Real **>();

  // Stratiform rain production rate [kg/kg/s]
  auto prain = get_field_in("precip_total_tend").get_view<const Real **>();
  
  auto pseudo_density_dry = get_field_in("pseudo_density_dry").get_view<const Real **>();
  
  // ------------------------------------------------------------------
  // These variables are "Computed" or pure outputs for the process
  // ------------------------------------------------------------------

  const auto aerdepwetis = get_field_out("aerdepwetis").get_view<Real **>();
  const auto aerdepwetcw = get_field_out("aerdepwetcw").get_view<Real **>();
  const auto aerdepwetis_convproc = get_field_out("aerdepwetis_convproc").get_view<Real **>();
  const auto conv_transport_tend =
      get_field_out("conv_transport_tend").get_view<Real ***>();
  const auto conv_incloud_wetdep_tend =
      get_field_out("conv_incloud_wetdep_tend").get_view<Real ***>();
  const auto conv_belowcloud_scav_tend =
      get_field_out("conv_belowcloud_scav_tend").get_view<Real ***>();
  // These contributions are only computed in columns where they apply (e.g.
  // convproc runs only in ZM-active columns), so reset them to zero at the
  // start of every time step to avoid carrying over values from the
  // previous step.
  Kokkos::deep_copy(conv_transport_tend, 0.0);
  Kokkos::deep_copy(conv_incloud_wetdep_tend, 0.0);
  Kokkos::deep_copy(conv_belowcloud_scav_tend, 0.0);

  const auto wet_geometric_mean_diameter_i =
      get_field_out("dgnumwet").get_view<Real ***>();
  const auto dry_geometric_mean_diameter_i =
      get_field_out("dgnum").get_view<Real ***>();
  const auto qaerwat = get_field_out("qaerwat").get_view<Real ***>();
  const auto wetdens = get_field_out("wetdens").get_view<Real ***>();

  // Zero out tendencies otherwise, they are initialized to junk values
  for(int m = 0; m < mam_coupling::num_aero_modes(); ++m) {
    Kokkos::deep_copy(dry_aero_tends_.int_aero_nmr[m], 0);
    for(int a = 0; a < mam4::num_species_mode(m); ++a) {
      Kokkos::deep_copy(dry_aero_tends_.int_aero_mmr[m][a], 0);
    }
  }
  // Zero out gas species tendencies
  for(int g = 0; g < mam_coupling::num_aero_gases(); ++g) {
    Kokkos::deep_copy(dry_aero_tends_.gas_mmr[g], 0);
  }

  // Note: Gas species tendencies are initialized here and computed by convproc
  // when convproc_do_gas=true. They are applied to the state later in run_impl().

  const auto &calsize_data  = calcsize_data_;
  const auto &scavimptblnum = scavimptblnum_;
  const auto &scavimptblvol = scavimptblvol_;
  const Real scav_fraction_in_cloud_strat  = scav_fraction_in_cloud_strat_;   
  const Real scav_fraction_in_cloud_conv = scav_fraction_in_cloud_conv_;
  const Real scav_fraction_below_cloud_strat  = scav_fraction_below_cloud_strat_;
  const Real activation_fraction_in_cloud_conv = activation_fraction_in_cloud_conv_;
  const auto &aero_config = aero_config_;
  const auto &dp_tmp = dp_tmp_;
  const auto &dpdry_tmp = dpdry_tmp_;
 
  // Check if convection processing is enabled
  const bool convproc_do_aer = convproc_do_aer_;
  const bool convproc_do_gas = convproc_do_gas_;
  const mam4::ConvectiveFlags convective_flags = convective_flags_;
  const bool do_convproc = do_convproc_;
  
  // Convection processing variables - only retrieve if enabled
  // These are passed to aero_model_wetdep but only used when do_convproc is true
  const_view_1d zm_cldtop_klev_in, zm_msemax_klev_in, zm_activity_in;
  const_view_2d zm_entr_up, zm_detr_up, zm_entr_dn;
  const_view_1d_int species_class;
  const_view_1d_int mmtoo_prevap_resusp;
  
  if(do_convproc) {
    // Get cloud top and base indices from ZM convection scheme
    zm_cldtop_klev_in = get_field_in("zm_cldtop_klev").get_view<const Real *>();
    zm_msemax_klev_in = get_field_in("zm_msemax_klev").get_view<const Real *>();
    
    // Get convection activity flag
    zm_activity_in = get_field_in("zm_activity").get_view<const Real *>();
    
    // Convection rates from ZM scheme
    zm_entr_up = get_field_in("zm_entr_up").get_view<const Real **>();
    zm_detr_up = get_field_in("zm_detr_up").get_view<const Real **>();
    zm_entr_dn = get_field_in("zm_entr_dn").get_view<const Real **>();
    
    // Species classification and resuspension mapping arrays
    // These were initialized in initialize_impl from mam4xx ConvProc defaults
    // Copy from host to device for GPU kernel access
    species_class = species_class_device_;
    mmtoo_prevap_resusp = mmtoo_prevap_resusp_device_;
  }

  // ZM convective tracer transport inputs (enabled=false if turned off)
#ifdef EAMXX_HAS_ZM
  const ZmTransportInputs zm_tr = get_zm_transport_inputs();
#endif

  // Loop over atmosphere columns
  Kokkos::parallel_for("MAMWetscav::run_impl::aero_model_wetdep",
      policy, KOKKOS_LAMBDA(const ThreadTeam &team) {
        const int icol = team.league_rank();  // column index

        const auto atm = mam_coupling::atmosphere_for_column(wet_atm, dry_atm, icol);
        // set surface state data
        // fetch column-specific subviews into aerosol prognostics
        mam4::Prognostics progs =
            mam_coupling::aerosols_for_column(dry_aero, icol);
        // fetch column-specific subviews into aerosol tendencies
        // Note: we are only updating interstitial aerosols.
        mam4::Tendencies tends =
            mam_coupling::interstitial_aerosols_tendencies_for_column(
                dry_aero_tends, icol);
        /// shallow_convective_precipitation_production
        const auto rprdsh_icol = ekat::subview(rprdsh, icol);
        // deep_convective_precipitation_production
        const auto rprddp_icol = ekat::subview(rprddp, icol);
        // deep_convective_precipitation_evaporation
        const auto evapcdp_icol = ekat::subview(evapcdp, icol);
        // shallow_convective_precipitation_evaporation =
        const auto evapcsh_icol = ekat::subview(evapcsh, icol);
        // deep_convective_cloud_fraction
        const auto dp_frac_icol = ekat::subview(dp_frac, icol);
        // shallow_convective_cloud_fraction    =
        const auto sh_frac_icol = ekat::subview(sh_frac, icol);

        const auto icwmrdp_col  = ekat::subview(icwmrdp, icol);
        const auto icwmrsh_icol = ekat::subview(icwmrsh, icol);
        const auto nevapr_icol  = ekat::subview(nevapr, icol);
        const auto cldt_icol    = ekat::subview(cldt, icol);

        const auto dlf_icol   = ekat::subview(dlf, icol);
        auto aerdepwetis_icol = ekat::subview(aerdepwetis, icol);
        auto aerdepwetcw_icol = ekat::subview(aerdepwetcw, icol);
        auto aerdepwetis_convproc_icol = ekat::subview(aerdepwetis_convproc, icol);
        auto conv_transport_tend_icol = ekat::subview(conv_transport_tend, icol);
        auto conv_incloud_wetdep_tend_icol =
            ekat::subview(conv_incloud_wetdep_tend, icol);
        auto conv_belowcloud_scav_tend_icol =
            ekat::subview(conv_belowcloud_scav_tend, icol);
        auto work_icol        = ekat::subview(work, icol);
        auto wet_diameter_icol =
            ekat::subview(wet_geometric_mean_diameter_i, icol);
        auto dry_diameter_icol =
            ekat::subview(dry_geometric_mean_diameter_i, icol);
        auto qaerwat_icol     = ekat::subview(qaerwat, icol);
        auto wetdens_icol     = ekat::subview(wetdens, icol);
        const auto prain_icol = ekat::subview(prain, icol);

        auto isprx_icol = ekat::subview(isprx, icol);
        
        // Convection processing variables - only initialize if enabled
        Kokkos::View<Real*> scratch1Dviews[mam4::ConvProc::Col1DViewInd::NumScratch];
        const_view_1d mu_icol, md_icol, eu_icol, du_icol, ed_icol;
        const_view_1d dp_icol, p_del_dry_icol;
        int ktop = 0;
        int kbot = 0;
        int zm_activity_icol = 0;  // Deep convection activity flag for this column
        
        if(do_convproc) {
          auto work_convproc_icol = ekat::subview(work_convproc, icol);
          // Initialize scratch arrays from work array for convective processing
          mam4::convproc::init_scratch_1d_views(scratch1Dviews, work_convproc_icol.data(), nlev);
          
          // Convection entrainment/detrainment rates from ZM scheme [1/s]
          eu_icol = ekat::subview(zm_entr_up, icol);
          du_icol = ekat::subview(zm_detr_up, icol);
          ed_icol = ekat::subview(zm_entr_dn, icol);

          // Get pressure thickness and remaining convproc variables
          // These are always needed, but some are only meaningful when do_convproc is true
          constexpr Real pa_to_mb = 0.01;
          const auto p_del_icol = ekat::subview(dry_atm.p_del, icol);
          auto dp_tmp_icol = ekat::subview(dp_tmp, icol);
          auto dpdry_tmp_icol = ekat::subview(dpdry_tmp, icol);
          const auto pseudo_density_dry_icol = ekat::subview(pseudo_density_dry, icol);
          Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev), [&](int kk) {
            dpdry_tmp_icol(kk) = pseudo_density_dry_icol(kk) * pa_to_mb;
            dp_tmp_icol(kk) = p_del_icol(kk) * pa_to_mb;
          });
          team.team_barrier();
          dp_icol = dp_tmp_icol;
          p_del_dry_icol = dpdry_tmp_icol;
          ktop = Kokkos::round(zm_cldtop_klev_in(icol));
          kbot = Kokkos::round(zm_msemax_klev_in(icol))+1;
          // Get deep convection activity flag (1 = active, 0 = inactive)
          zm_activity_icol = Kokkos::round(zm_activity_in(icol));
        } 

        mam4::wetdep::aero_model_wetdep(
            team, atm, progs, tends, dt,
            scav_fraction_in_cloud_strat,
            scav_fraction_in_cloud_conv,
            scav_fraction_below_cloud_strat,
            activation_fraction_in_cloud_conv,
            // inputs
            cldt_icol, rprdsh_icol, rprddp_icol, evapcdp_icol, evapcsh_icol,
            dp_frac_icol, sh_frac_icol, icwmrdp_col, icwmrsh_icol, nevapr_icol,
            dlf_icol, prain_icol, scavimptblnum, scavimptblvol, calsize_data,
            // in/out calcsize and water_uptake
            wet_diameter_icol, dry_diameter_icol, qaerwat_icol, wetdens_icol,
            // output
            aerdepwetis_icol, aerdepwetcw_icol, work_icol, isprx_icol,
           // output: convective aerosol wet deposition (interstitial)
           aerdepwetis_convproc_icol,
           // output: contributions to the interstitial tendency
           conv_transport_tend_icol, conv_incloud_wetdep_tend_icol,
           conv_belowcloud_scav_tend_icol,
           // Convection parameters
           scratch1Dviews,
           du_icol, eu_icol, ed_icol,
           dp_icol, p_del_dry_icol,
           ktop, kbot,
           convproc_do_aer, convproc_do_gas,
           convective_flags,
           zm_activity_icol,
           species_class.data(), mmtoo_prevap_resusp.data(),
           aero_config);
        
        team.team_barrier();
        // update interstitial aerosol state
        Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev), [&](int kk) {
          for(int m = 0; m < mam_coupling::num_aero_modes(); ++m) {
            const auto n_mode_i       = progs.n_mode_i[m];
            const auto tends_n_mode_i = tends.n_mode_i[m];
            n_mode_i(kk) += tends_n_mode_i(kk) * dt;
            for(int a = 0; a < mam4::num_species_mode(m); ++a) {
              const auto q_aero_i       = progs.q_aero_i[m][a];
              const auto tends_q_aero_i = tends.q_aero_i[m][a];
              q_aero_i(kk) += tends_q_aero_i(kk) * dt;
            }
          }
        });  // parallel_for for update interstitial aerosol state

        // update gas species from convproc tendencies
        // Gas species tendencies are computed when convproc_do_gas=true
        Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev), [&](int kk) {
          for(int g = 0; g < mam_coupling::num_aero_gases(); ++g) {
            const auto gas_mmr_col = dry_aero.gas_mmr[g];
            const auto gas_mmr_tend_col = dry_aero_tends.gas_mmr[g];
            gas_mmr_col(icol, kk) += gas_mmr_tend_col(icol, kk) * dt;
          }
        });  // parallel_for for update gas mixing ratios

#ifdef EAMXX_HAS_ZM
        // -------------------------------------------------------------------
        // ZM convective tracer transport (EAM: convect_deep_tend_2 ->
        // zm_conv_tend_2 -> zm_transport_tracer), applied after wet
        // deposition so the transport sees the scavenged state.
        // Dry formulation: transport the dry MAM state here. (The moist
        // formulation transports wet_aero_ after post_process, below.)
        // -------------------------------------------------------------------
        if(zm_tr.enabled && zm_tr.is_dry &&
           Kokkos::round(zm_tr.activity(icol)) > 0) {
          team.team_barrier();
          MAMWetscav::zm_tracer_transport_column(team, zm_tr, icol, nlev, dt,
                                                 atm, progs, dry_atm.p_del,
                                                 pseudo_density_dry);
        }
#endif
      });    // icol parallel_for loop

  // call post processing to convert dry mixing ratios to wet mixing ratios
  // and update the state
  Kokkos::fence();
  post_process(wet_aero_, dry_aero_, dry_atm_);
  Kokkos::fence();  // wait before returning to calling function

#ifdef EAMXX_HAS_ZM
  // -------------------------------------------------------------------------
  // ZM convective tracer transport, moist formulation
  // (zm_tracer_transport_is_dry = false): EAMxx tracers are wet mixing
  // ratios, so transport wet_aero_ (already updated by post_process) with
  // the moist pseudo density.
  // -------------------------------------------------------------------------
  if(zm_tr.enabled && !zm_tr.is_dry) {
    const mam_coupling::AerosolState &wet_aero = wet_aero_;
    Kokkos::parallel_for("MAMWetscav::run_impl::zm_tracer_transport_wet",
        policy, KOKKOS_LAMBDA(const ThreadTeam &team) {
          const int icol = team.league_rank();
          if(Kokkos::round(zm_tr.activity(icol)) <= 0) return;
          const auto atm =
              mam_coupling::atmosphere_for_column(wet_atm, dry_atm, icol);
          const mam4::Prognostics wet_progs =
              mam_coupling::interstitial_aerosols_for_column(wet_aero, icol);
          MAMWetscav::zm_tracer_transport_column(team, zm_tr, icol, nlev, dt,
                                                 atm, wet_progs, wet_atm.p_del,
                                                 pseudo_density_dry);
        });
    Kokkos::fence();
  }
#endif
}

// =========================================================================================
}  // namespace scream
