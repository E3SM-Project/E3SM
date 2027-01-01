#ifndef EAMXX_MAM_MICROPHYSICS_HPP
#define EAMXX_MAM_MICROPHYSICS_HPP

#include <physics/mam/eamxx_mam_generic_process_interface.hpp>
#include <physics/mam/mam_coupling.hpp>

#include "readfiles/tracer_reader_utils.hpp"
// For calling MAM4 processes
#include <mam4xx/mam4.hpp>
#include <string>


namespace scream {
class DataInterpolation;
// The process responsible for handling MAM4 aerosol microphysics. The AD
// stores exactly ONE instance of this class in its list of subcomponents.
class MAMMicrophysics final : public MAMGenericInterface {
  using KT = ekat::KokkosTypes<DefaultDevice>;

  // views for single- and multi-column data
  using view_1d       = typename KT::template view_1d<Real>;
  using view_2d       = typename KT::template view_2d<Real>;
  using view_3d       = typename KT::template view_3d<Real>;
  using const_view_1d = typename KT::template view_1d<const Real>;
  using const_view_2d = typename KT::template view_2d<const Real>;

  using view_1d_host = typename KT::view_1d<Real>::host_mirror_type;

  using view_int_2d = typename KT::template view_2d<int>;

  // a thread team dispatched to a single vertical column
  using ThreadTeam = mam4::ThreadTeam;

 public:
  // Constructor
  MAMMicrophysics(const ekat::Comm &comm, const ekat::ParameterList &params);

  // --------------------------------------------------------------------------
  // AtmosphereProcess overrides (see share/atm_process/atmosphere_process.hpp)
  // --------------------------------------------------------------------------

  // The name of the subcomponent
  std::string name() const override { return "mam_aero_microphysics"; }

  // grid
  void create_requests() override;

  // management of common atm process memory
  size_t requested_buffer_size_in_bytes() const override;
  void init_buffers(const ATMBufferManager &buffer_manager) override;

  // Initialize variables
  void initialize_impl(const RunType run_type) override;

  // Run the process by one time step
  void run_impl(const double dt) override;

  // Finalize
  void finalize_impl() override {/*Do nothing*/};

 private:
  void run_microphysics_kernels(const double dt, const double eccf);
  // Output extra mam4xx diagnostics.
  bool extra_mam4_aero_microphys_diags_ = false;

  // The orbital year, used for zenith angle calculations:
  // If > 0, use constant orbital year for duration of simulation
  // If < 0, use year from timestamp for orbital parameters
  int m_orbital_year;

  // Orbital parameters, used for zenith angle calculations.
  // If >= 0, bypass computation based on orbital year and use fixed parameters
  // If <  0, compute based on orbital year, specified above
  // These variables are required to be double.
  double m_orbital_eccen;  // Eccentricity
  double m_orbital_obliq;  // Obliquity
  double m_orbital_mvelp;  // Vernal Equinox Mean Longitude of Perihelion

  struct Config {
    // Number of so4(+nh4) monolayers needed to "age" a carbon particle.
    // In E3SM this is read in from an input file and is 8 by default.
    // From input parameter mam4_number_so4_monolayers_to_age_carbon_particle
    unsigned n_so4_monolayers_pcage = 8;

    // turn on/off gas phase chemistry (namelist: mam4_do_gas_phase_chemistry)
    bool compute_gas_phase_chemistry = true;

    // turn on/off aqueous chemistry / setsox (namelist: mam4_do_aqueous_phase_chemistry)
    bool compute_aqueous_phase_chemistry = true;

    // stratospheric chemistry parameters
    mam4::microphysics::LinozConf linoz;

    // aqueous chemistry parameters
    mam4::mo_setsox::Config setsox;

    // aero microphysics configuration (see impl/mam4_amicphys.cpp)
    mam4::microphysics::AmicPhysConfig amicphys;
  };
  Config config_;
  // MAM4 aerosol particle size description
  mam4::AeroConfig aero_config_;

  // photolysis rate table (column-independent)
  mam4::mo_photo::PhotoTableData photo_table_;

  // column areas, latitudes, longitudes
  const_view_1d col_latitudes_;

  // surface albedo: shortwave, direct
  const_view_1d d_sfc_alb_dir_vis_;


  view_2d work_photo_table_;
  // LINOZ chlorine loading (mam4_chlorine_loading_type)
  //  FIXED: one value, set in initialize; LINEAR: records used every step
  bool chlorine_loading_fixed_ = true;
  Real chlorine_loading_ = 0;
  std::vector<Real> chlorine_values_;            // LINEAR: record values
  std::vector<util::TimeStamp> chlorine_times_;  // LINEAR: record times
  util::TimeStamp chlorine_model_start_;         // LINEAR: model start, and
  util::TimeStamp chlorine_ymd_ts_;              // the date it lines up with
  view_3d photo_rates_;
  // names of oxi variants
  std::vector<std::string> var_names_oxi_;
  // names of linoz field
  std::vector<std::string> var_names_linoz_;

  // data interpolation object for oxi invariants
  std::shared_ptr<DataInterpolation>    data_interp_oxid_;
  void set_oxid_reader();
  // data interpolation object for linoz fields
  std::shared_ptr<DataInterpolation>    data_interp_linoz_;
  void set_linoz_reader();
  view_3d invariants_;
  std::shared_ptr<DataInterpolation>    data_interp_exo_coldens_;
  std::vector<Field> exo_coldens_fields_;
  void set_exo_coldens_reader();
  // Vertical emission uses 9 files, here I am using std::vector to stote
  // instance of each file.
  std::map<std::string, std::vector<std::string>> elevated_emis_var_names_;
  // data interpolation object for elevated emissions
  std::vector<std::shared_ptr<DataInterpolation>> data_interp_elevated_emissions_;
  void set_elevated_emissions_reader();
  std::vector<std::string> extfrc_lst_;

  view_3d extfrc_;
  mam_coupling::ForcingHelper forcings_[mam4::gas_chemistry::extcnt];

  view_1d_host acos_cosine_zenith_host_;
  view_1d acos_cosine_zenith_;

  view_int_2d index_season_lai_;
  // // dq/dt for convection [kg/kg/s]
  view_1d cmfdqr_;
  view_2d work_set_het_;
  // aerosol state variables
  mam_coupling::AerosolState wet_aero_, dry_aero_;
  // wet mixing ratios (water species)
  mam_coupling::WetAtmosphere wet_atm_;
  // dry mixing ratios (water species)
  mam_coupling::DryAtmosphere dry_atm_;
  // workspace manager for internal local variables
  mam_coupling::Buffer buffer_;

  // Work arrays for return values from
  // perform_atmospheric_chemistry_and_microphysics
  view_2d dflx_;
  view_2d dvel_;
  int num_2d_scratch_ = 9;
  int get_len_temporary_views();
  void init_temporary_views();
  int len_temporary_views_{0};

  view_3d state_q_, qqcw_pcnst_, qq_, qqcw_, vmr_,vmr0_, vmrcw_;
  view_3d het_rates_, vmr_pregas_, vmr_precld_;

  view_3d dqdt_aqso4_,dqdt_aqh2so4_;

  view_3d dgncur_awet_, dgncur_a_, wetdens_;

  void add_io_docstring_to_fields_with_mixed_units(const std::map<std::string, std::string> &flds) {
    using str_atts_t = std::map<std::string,std::string>;
    for (const auto &pair : flds) {
      // Get the field, and add a docstring to its string attributes
      // This is used to document that the field contains heterogeneous
      // quantities, i.e., species have different units.
      auto &f = get_field_out(pair.first);
      auto &io_str_atts = f.get_header().get_extra_data<str_atts_t>("io: string attributes");
      io_str_atts["doc"] = pair.second;
    }
  }
};  // MAMMicrophysics

}  // namespace scream

#endif  // EAMXX_MAM_MICROPHYSICS_HPP
