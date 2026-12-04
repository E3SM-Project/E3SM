#include "eamxx_cosp.hpp"
#include "cosp_functions.hpp"
#include "share/physics/physics_constants.hpp"
#include "share/util/eamxx_universal_constants.hpp"
#include "share/physics/eamxx_common_physics_functions.hpp"
#include "share/property_checks/field_within_interval_check.hpp"
#include "share/field/field_utils.hpp"
#include "share/util/eamxx_timing.hpp"

#include <ekat_team_policy_utils.hpp>
#include <ekat_assert.hpp>
#include <ekat_units.hpp>

#include <cmath>

namespace scream
{
// =========================================================================================
Cosp::Cosp (const ekat::Comm& comm, const ekat::ParameterList& params)
  : AtmosphereProcess(comm, params)
{
   // Determine how often to call COSP; units can be steps or hours
  m_cosp_frequency = m_params.get<Int>("cosp_frequency", 1);
  m_cosp_frequency_units = m_params.get<std::string>("cosp_frequency_units", "steps");
  EKAT_REQUIRE_MSG(
    (m_cosp_frequency_units == "steps") || (m_cosp_frequency_units == "hours"),
    "cosp_frequency_units " + m_cosp_frequency_units + " not supported"
  );

  // How many subcolumns to use for COSP
  m_num_subcols = m_params.get<Int>("cosp_subcolumns", 10);

  // Which COSP implementation to use: the original Fortran library, or the C++/Kokkos port.
  // The switch is temporary, and will be removed once the C++ port is validated.
  m_cosp_impl = m_params.get<std::string>("cosp_impl", "fortran");
  EKAT_REQUIRE_MSG(
    (m_cosp_impl == "fortran") || (m_cosp_impl == "cxx"),
    "cosp_impl " + m_cosp_impl + " not supported (valid values: fortran, cxx)"
  );
}

// =========================================================================================
void Cosp::create_requests()
{
  using namespace ekat::units;
  using namespace ekat::prefixes;
  using namespace ShortFieldTagsNames;

  // The units of mixing ratio Q are technically non-dimensional.
  // Nevertheless, for output reasons, we like to see 'kg/kg'.
  auto percent = none.rename("%");
  auto micron = micro*m;
  auto m2 = pow(m, 2);
  auto s2 = pow(s, 2);

  m_grid = m_grids_manager->get_grid("physics");
  const auto& grid_name = m_grid->name();
  m_num_cols = m_grid->get_num_local_dofs(); // Number of columns on this rank
  m_num_levs = m_grid->get_num_vertical_levels();  // Number of levels per column

  // Define the different field layouts that will be used for this process

  // Layout for 3D (2d horiz X 1d vertical) variable defined at mid-level and interfaces
  FieldLayout scalar2d     = m_grid->get_2d_scalar_layout();
  FieldLayout scalar3d_mid = m_grid->get_3d_scalar_layout(LEV);
  FieldLayout scalar3d_int = m_grid->get_3d_scalar_layout(ILEV);
  FieldLayout scalar4d_ctptau ( {COL,CMP,CMP},
                                {m_num_cols,m_num_tau,m_num_ctp},
                                {e2str(COL), "cosp_tau", "cosp_prs"});
  FieldLayout scalar4d_cthtau ( {COL,CMP,CMP},
                                {m_num_cols,m_num_tau,m_num_cth},
                                {e2str(COL), "cosp_tau", "cosp_cth"});

  // Set of fields used strictly as input
  //                  Name in AD     Layout               Units   Grid       Group
  add_field<Required>("surf_radiative_T", scalar2d    , K,      grid_name);
  //add_field<Required>("surfelev",    scalar2d    , m,      grid_name);
  //add_field<Required>("landmask",    scalar2d    , nondim, grid_name);
  add_field<Required>(FieldIdentifier("sunlit_mask", scalar2d, none, grid_name, DataType::IntType));
  add_field<Required>("p_mid",             scalar3d_mid, Pa,     grid_name);
  add_field<Required>("p_int",             scalar3d_int, Pa,     grid_name);
  //add_field<Required>("height_mid",  scalar3d_mid, m,      grid_name);
  //add_field<Required>("height_int",  scalar3d_int, m,      grid_name);
  add_field<Required>("T_mid",            scalar3d_mid, K,      grid_name);
  add_field<Required>("phis",             scalar2d    , m2/s2,  grid_name);
  add_field<Required>("pseudo_density",   scalar3d_mid, Pa,     grid_name);
  add_field<Required>("cldfrac_rad",      scalar3d_mid, none,   grid_name);
  add_tracer<Required>("qv", m_grid, kg/kg);
  add_tracer<Required>("qc", m_grid, kg/kg);
  add_tracer<Required>("qi", m_grid, kg/kg);
  // Optical properties, should be computed in radiation interface
  add_field<Required>("dtau067",     scalar3d_mid, none, grid_name); // 0.67 micron optical depth
  add_field<Required>("dtau105",     scalar3d_mid, none, grid_name); // 10.5 micron optical depth
  // Effective radii, should be computed in either microphysics or radiation interface
  // TODO: should these be meters or microns? Was meters before, but using "m" instead
  // of "micron" seemed to cause prim_model_finalize to throw error with the following:
  // ABORTING WITH ERROR: Error! prim_init_model_f90 was not called yet (or prim_finalize_f90 was already called).
  // P3 defines this field with micron instead of meters units, so is this a unit conversion issue?
  add_field<Required>("eff_radius_qc",     scalar3d_mid, micron,      grid_name);
  add_field<Required>("eff_radius_qi",     scalar3d_mid, micron,      grid_name);
  // Set of fields used strictly as output
  // NOTE we set their corresponding masks in init impl
  add_field<Computed>("isccp_cldtot", scalar2d, percent, grid_name);
  add_field<Computed>("isccp_ctptau", scalar4d_ctptau, percent, grid_name, 1);
  add_field<Computed>("modis_ctptau", scalar4d_ctptau, percent, grid_name, 1);
  add_field<Computed>("misr_cthtau", scalar4d_cthtau, percent, grid_name, 1);

  // We can allocate these now
  m_z_mid = Field(FieldIdentifier("z_mid",scalar3d_mid,m,grid_name),true);
  m_z_int = Field(FieldIdentifier("z_int",scalar3d_int,m,grid_name),true);
  m_sunlit_real = Field(FieldIdentifier("sunlit_mask_real",scalar2d,none,grid_name),true);
}

// =========================================================================================
void Cosp::initialize_impl (const RunType /* run_type */)
{
  // Set up the Fortran COSP, or the scratch space of the C++ one
  if (m_cosp_impl == "fortran") {
    CospFunc::initialize(m_num_cols, m_num_subcols, m_num_levs);
  } else {
    m_cxx_ws = cosp::Functions<Real,DefaultDevice>::Workspace(m_num_cols, m_num_subcols, m_num_levs);
  }

  using namespace ShortFieldTagsNames;
  using namespace ekat::units;

  // Create the masks for the cosp output fields. Each has its own mask, which is only updated
  // when we run cosp (which may be less often than the sunlit mask is refreshed), so that the
  // mask says where the data is valid. Initially, the masks are all invalid (cosp has not run yet)
  FieldLayout scalar2d_cldtot ( {COL}, {m_num_cols}, {e2str(COL)});
  FieldLayout scalar4d_ctptau ( {COL,CMP,CMP},
                                {m_num_cols,m_num_tau,m_num_ctp},
                                {e2str(COL), "cosp_tau", "cosp_prs"});
  FieldLayout scalar4d_cthtau ( {COL,CMP,CMP},
                                {m_num_cols,m_num_tau,m_num_cth},
                                {e2str(COL), "cosp_tau", "cosp_cth"});

  FieldIdentifier mcld_fid ("sunlit_mask_cldtot", scalar2d_cldtot, none, m_grid->name(), DataType::IntType);
  FieldIdentifier mctp_fid ("sunlit_mask_ctptau", scalar4d_ctptau, none, m_grid->name(), DataType::IntType);
  FieldIdentifier mcth_fid ("sunlit_mask_cthtau", scalar4d_cthtau, none, m_grid->name(), DataType::IntType);
  Field mcld(mcld_fid,true);
  Field mctp(mctp_fid,true);
  Field mcth(mcth_fid,true);
  std::map<std::string,Field> masks = {
    {"isccp_cldtot", mcld},
    {"isccp_ctptau", mctp},
    {"modis_ctptau", mctp},
    {"misr_cthtau",  mcth},
  };
  // Set the mask field for each of the cosp computed fields
  std::list<std::string> vnames = {"isccp_cldtot", "isccp_ctptau", "modis_ctptau", "misr_cthtau"};
  for (const auto& field_name : vnames) {
    // the mask is the sunlit mask at the time cosp ran (night values are fill_value)
    auto& f = get_field_out(field_name);

    f.set_valid_mask(masks.at(field_name));
  }

  using namespace ekat::units;

  // Add COSP dimension coordinate variables and their bounds as geometry data.
  // Values come directly from the COSP simulator (mod_cosp_config) via the F90 interface.

  // Layouts for 1D coordinate variables
  FieldLayout cosp_tau_layout ({CMP}, {m_num_tau}, {"cosp_tau"});
  FieldLayout cosp_prs_layout ({CMP}, {m_num_ctp}, {"cosp_prs"});
  FieldLayout cosp_cth_layout ({CMP}, {m_num_cth}, {"cosp_cth"});
  // Layouts for 2D bounds variables (dim x 2)
  FieldLayout cosp_tau_bnds_layout ({CMP,CMP}, {m_num_tau,2}, {"cosp_tau","nbnd"});
  FieldLayout cosp_prs_bnds_layout ({CMP,CMP}, {m_num_ctp,2}, {"cosp_prs","nbnd"});
  FieldLayout cosp_cth_bnds_layout ({CMP,CMP}, {m_num_cth,2}, {"cosp_cth","nbnd"});

  auto cosp_tau_f      = m_grid->create_geometry_data("cosp_tau",      cosp_tau_layout,     none);
  auto cosp_prs_f      = m_grid->create_geometry_data("cosp_prs",      cosp_prs_layout,     Pa);
  auto cosp_cth_f      = m_grid->create_geometry_data("cosp_cth",      cosp_cth_layout,     m);
  auto cosp_tau_bnds_f = m_grid->create_geometry_data("cosp_tau_bnds", cosp_tau_bnds_layout, none);
  auto cosp_prs_bnds_f = m_grid->create_geometry_data("cosp_prs_bnds", cosp_prs_bnds_layout, Pa);
  auto cosp_cth_bnds_f = m_grid->create_geometry_data("cosp_cth_bnds", cosp_cth_bnds_layout, m);

  // In IO, make the output of this geo data conditional to vars using it being present in the stream
  cosp_tau_f.get_header().set_extra_data("io_output_if_dim_exists", std::string("cosp_tau"));
  cosp_prs_f.get_header().set_extra_data("io_output_if_dim_exists", std::string("cosp_prs"));
  cosp_cth_f.get_header().set_extra_data("io_output_if_dim_exists", std::string("cosp_cth"));
  cosp_tau_bnds_f.get_header().set_extra_data("io_output_if_dim_exists", std::string("cosp_tau"));
  cosp_prs_bnds_f.get_header().set_extra_data("io_output_if_dim_exists", std::string("cosp_prs"));
  cosp_cth_bnds_f.get_header().set_extra_data("io_output_if_dim_exists", std::string("cosp_cth"));

  // Retrieve bin centers and edges from the Fortran COSP interface (mod_cosp_config).
  // The F90 arrays for edges have shape (2, nbins) in Fortran column-major order, so the
  // flat memory layout is [lower_0, upper_0, lower_1, upper_1, ...], which maps directly
  // onto the (nbins, 2) host views below.
  auto tau_h      = cosp_tau_f.get_view<Real*,Host>();
  auto tau_bnds_h = cosp_tau_bnds_f.get_view<Real**,Host>();
  auto prs_h      = cosp_prs_f.get_view<Real*,Host>();
  auto prs_bnds_h = cosp_prs_bnds_f.get_view<Real**,Host>();
  auto cth_h      = cosp_cth_f.get_view<Real*,Host>();
  auto cth_bnds_h = cosp_cth_bnds_f.get_view<Real**,Host>();

  cosp_c2f_get_bins(tau_h.data(), tau_bnds_h.data(),
                    prs_h.data(), prs_bnds_h.data(),
                    cth_h.data(), cth_bnds_h.data());

  cosp_tau_f.sync_to_dev();
  cosp_tau_bnds_f.sync_to_dev();
  cosp_prs_f.sync_to_dev();
  cosp_prs_bnds_f.sync_to_dev();
  cosp_cth_f.sync_to_dev();
  cosp_cth_bnds_f.sync_to_dev();

  // Set "bounds" CF attribute on each coordinate variable to link to its bounds variable
  using stratts_t = std::map<std::string,std::string>;
  cosp_tau_f.get_header().get_extra_data<stratts_t>("io: string attributes")["bounds"] = "cosp_tau_bnds";
  cosp_prs_f.get_header().get_extra_data<stratts_t>("io: string attributes")["bounds"] = "cosp_prs_bnds";
  cosp_cth_f.get_header().get_extra_data<stratts_t>("io: string attributes")["bounds"] = "cosp_cth_bnds";
}

// =========================================================================================
void Cosp::run_impl (const double dt)
{
  // Determine if we should update COSP this timestep
  // First get frequency in steps
  int cosp_freq_in_steps = 1;
  if (m_cosp_frequency_units == "steps") {
      cosp_freq_in_steps = m_cosp_frequency;
  } else if (m_cosp_frequency_units == "hours") {
      // dt may be fractional (e.g. 7.5 s) or below 1 s when physics is subcycled
      // within the coupling step, so check divisibility in floating point
      // rather than with an integer modulo on a truncated dt.
      const double steps_per_hour = 3600.0 / dt;
      const int steps_per_hour_int = std::lround(steps_per_hour);
      EKAT_REQUIRE_MSG(steps_per_hour_int>0 &&
                       std::abs(steps_per_hour-steps_per_hour_int) <= 1e-6*steps_per_hour,
          "cosp_frequency_units is hours but dt does not evenly divide 1 hour\n"
          "  - dt: " + std::to_string(dt) + "\n");
      cosp_freq_in_steps = m_cosp_frequency * steps_per_hour_int;
  } else {
      EKAT_ERROR_MSG("cosp_frequency_units " + m_cosp_frequency_units + " not supported");
  }

  // Make sure cosp frequency is multiple of rad frequency?

  // Compare frequency in steps with current timestep
  auto update_cosp = cosp_do(cosp_freq_in_steps, start_of_step_ts().get_num_steps());

  // Call COSP wrapper routines
  if (update_cosp) {
    // Compute z_mid
    start_timer("EAMxx::cosp::z_mid");
    const auto T_mid_d = get_field_in("T_mid").get_view<const Real**>();
    const auto qv_d  = get_field_in("qv").get_view<const Real**>();
    const auto p_mid_d = get_field_in("p_mid").get_view<const Real**>();
    const auto phis_d  = get_field_in("phis").get_view<const Real*>();
    const auto pseudo_density_d = get_field_in("pseudo_density").get_view<const Real**>();
    const auto z_mid_d = m_z_mid.get_view<Real**>();
    const auto z_int_d = m_z_int.get_view<Real**>();
    const auto ncol = m_num_cols;
    const auto nlev = m_num_levs;

    using KT       = KokkosTypes<DefaultDevice>;
    using ExeSpace = typename KT::ExeSpace;
    using TPF      = ekat::TeamPolicyFactory<ExeSpace>;
    using PF       = scream::PhysicsFunctions<DefaultDevice>;

    const auto scan_policy = TPF::get_thread_range_parallel_scan_team_policy(ncol, nlev);
    const Real g = physics::Constants<Real>::gravit.value;
    Kokkos::parallel_for(scan_policy, KOKKOS_LAMBDA (const KT::MemberType& team) {
        const int i = team.league_rank();
        const auto p_mid_s = ekat::subview(p_mid_d, i);
        const auto T_mid_s = ekat::subview(T_mid_d, i);
        const auto qv_s = ekat::subview(qv_d, i);
        const auto z_int_s = ekat::subview(z_int_d, i);
        const auto z_mid_s = ekat::subview(z_mid_d, i);
        const Real z_surf  = phis_d(i) / g;
        const auto pseudo_density_s = ekat::subview(pseudo_density_d, i);

        // 1. Compute dz (recycle z_mid_s as a temporary)
        const auto dz_s = z_mid_s; // 
        PF::calculate_dz(team, pseudo_density_s, p_mid_s, T_mid_s, qv_s, dz_s);
        team.team_barrier();

        // 2. Compute z_int (vertical scan)
        PF::calculate_z_int(team,nlev,dz_s,z_surf,z_int_s);
        team.team_barrier();

        // 3. Compute z_mid (int->mid interpolation)
        PF::calculate_z_mid(team,nlev,z_int_s,z_mid_s);
        team.team_barrier();
    });
    Kokkos::fence();
    stop_timer("EAMxx::cosp::z_mid");

    if (m_cosp_impl == "fortran") {
      run_fortran();
    } else {
      run_cxx();
    }

    // Update the masks of the output fields with the sunlit mask (broadcasting it for the 4d fields)
    const auto& sunlit = get_field_in("sunlit_mask");
    get_field_out("isccp_cldtot").get_valid_mask().deep_copy(sunlit);
    auto& ctptau = get_field_out("isccp_ctptau").get_valid_mask();
    auto& cthtau = get_field_out("misr_cthtau").get_valid_mask();

    auto sunlit_v = sunlit.get_view<const int*>();
    auto ctptau_v = ctptau.get_view<int***>();
    auto cthtau_v = cthtau.get_view<int***>();
    auto do_ctp = KOKKOS_LAMBDA (int icol, int itau, int ictp) {
      ctptau_v(icol,itau,ictp) = sunlit_v(icol);
    };
    auto do_cth = KOKKOS_LAMBDA (int icol, int itau, int icth) {
      cthtau_v(icol,itau,icth) = sunlit_v(icol);
    };
    using exec_space = typename DefaultDevice::execution_space;
    using policy_t = Kokkos::MDRangePolicy<exec_space,Kokkos::Rank<3>>;
    policy_t policy_ctp({0,0,0},{m_num_cols,m_num_tau,m_num_ctp});
    policy_t policy_cth({0,0,0},{m_num_cols,m_num_tau,m_num_cth});
    Kokkos::parallel_for(policy_ctp,do_ctp);
    Kokkos::parallel_for(policy_cth,do_cth);
  }
}

// =========================================================================================
void Cosp::run_fortran ()
{
  // The Fortran COSP runs on host: get host views, which CospFunc::main then copies to
  // layoutLeft views to permute the indices for F90.

  // Ensure host data of input fields is up to date
  start_timer("EAMxx::cosp::sync_to_host");
  get_field_in("qv").sync_to_host();
  get_field_in("qc").sync_to_host();
  get_field_in("qi").sync_to_host();
  get_field_in("surf_radiative_T").sync_to_host();
  get_field_in("T_mid").sync_to_host();
  get_field_in("p_mid").sync_to_host();
  get_field_in("p_int").sync_to_host();
  get_field_in("cldfrac_rad").sync_to_host();
  get_field_in("eff_radius_qc").sync_to_host();
  get_field_in("eff_radius_qi").sync_to_host();
  get_field_in("dtau067").sync_to_host();
  get_field_in("dtau105").sync_to_host();

  m_sunlit_real.deep_copy(get_field_in("sunlit_mask"));
  m_sunlit_real.sync_to_host();
  m_z_mid.sync_to_host();
  stop_timer("EAMxx::cosp::sync_to_host");

  const auto z_mid_h = m_z_mid.get_view<const Real**,Host>();
  const auto T_mid_h   = get_field_in("T_mid").get_view<const Real**, Host>();
  const auto qv_h      = get_field_in("qv").get_view<const Real**, Host>();
  const auto p_mid_h   = get_field_in("p_mid").get_view<const Real**,Host>();
  const auto qc_h      = get_field_in("qc").get_view<const Real**, Host>();
  const auto qi_h      = get_field_in("qi").get_view<const Real**, Host>();
  const auto sunlit_h  = m_sunlit_real.get_view<const Real*, Host>();
  const auto skt_h     = get_field_in("surf_radiative_T").get_view<const Real*, Host>();
  const auto p_int_h   = get_field_in("p_int").get_view<const Real**, Host>();
  const auto cldfrac_h = get_field_in("cldfrac_rad").get_view<const Real**, Host>();
  const auto reff_qc_h = get_field_in("eff_radius_qc").get_view<const Real**, Host>();
  const auto reff_qi_h = get_field_in("eff_radius_qi").get_view<const Real**, Host>();
  const auto dtau067_h = get_field_in("dtau067").get_view<const Real**, Host>();
  const auto dtau105_h = get_field_in("dtau105").get_view<const Real**, Host>();

  auto isccp_cldtot_h = get_field_out("isccp_cldtot").get_view<Real*, Host>();
  auto isccp_ctptau_h = get_field_out("isccp_ctptau").get_view<Real***, Host>();
  auto modis_ctptau_h = get_field_out("modis_ctptau").get_view<Real***, Host>();
  auto misr_cthtau_h  = get_field_out("misr_cthtau"). get_view<Real***, Host>();

  Real emsfc_lw = 0.99;
  start_timer("EAMxx::cosp::main");
  CospFunc::main(
          m_num_cols, m_num_subcols, m_num_levs, m_num_tau, m_num_ctp, m_num_cth, emsfc_lw,
          sunlit_h, skt_h, T_mid_h, p_mid_h, p_int_h, z_mid_h, qv_h, qc_h, qi_h,
          cldfrac_h, reff_qc_h, reff_qi_h, dtau067_h, dtau105_h,
          isccp_cldtot_h, isccp_ctptau_h, modis_ctptau_h, misr_cthtau_h
  );
  stop_timer("EAMxx::cosp::main");

  // Mask night values
  start_timer("EAMxx::cosp::night_mask");
  constexpr auto fill_value = constants::fill_value<Real>;
  for (int i = 0; i < m_num_cols; i++) {
    if (sunlit_h(i) == 0) {
      // if night, set to fill val
      isccp_cldtot_h(i) = fill_value;
      for (int j = 0; j < m_num_tau; j++) {
        for (int k = 0; k < m_num_ctp; k++) {
          isccp_ctptau_h(i,j,k) = fill_value;
          modis_ctptau_h(i,j,k) = fill_value;
        }
        for (int k = 0; k < m_num_cth; k++) {
          misr_cthtau_h (i,j,k) = fill_value;
        }
      }
    }
  }
  stop_timer("EAMxx::cosp::night_mask");

  // Make sure dev data is up to date
  start_timer("EAMxx::cosp::sync_to_dev");
  get_field_out("isccp_cldtot").sync_to_dev();
  get_field_out("isccp_ctptau").sync_to_dev();
  get_field_out("modis_ctptau").sync_to_dev();
  get_field_out("misr_cthtau").sync_to_dev();
  stop_timer("EAMxx::cosp::sync_to_dev");
}

// =========================================================================================
void Cosp::run_cxx ()
{
  // The C++ COSP runs on device, directly on the fields
  using CF = cosp::Functions<Real,DefaultDevice>;

  const auto sunlit = get_field_in("sunlit_mask").get_view<const int*>();
  auto isccp_cldtot = get_field_out("isccp_cldtot").get_view<Real*>();
  auto isccp_ctptau = get_field_out("isccp_ctptau").get_view<Real***>();
  auto modis_ctptau = get_field_out("modis_ctptau").get_view<Real***>();
  auto misr_cthtau  = get_field_out("misr_cthtau").get_view<Real***>();

  const Real emsfc_lw = 0.99;
  start_timer("EAMxx::cosp::main");
  CF::cosp_main(m_num_cols, m_num_subcols, m_num_levs, emsfc_lw, sunlit,
                get_field_in("surf_radiative_T").get_view<const Real*>(),
                get_field_in("T_mid").get_view<const Real**>(),
                get_field_in("p_mid").get_view<const Real**>(),
                get_field_in("p_int").get_view<const Real**>(),
                m_z_mid.get_view<const Real**>(),
                get_field_in("qv").get_view<const Real**>(),
                get_field_in("qc").get_view<const Real**>(),
                get_field_in("qi").get_view<const Real**>(),
                get_field_in("cldfrac_rad").get_view<const Real**>(),
                get_field_in("eff_radius_qc").get_view<const Real**>(),
                get_field_in("eff_radius_qi").get_view<const Real**>(),
                get_field_in("dtau067").get_view<const Real**>(),
                get_field_in("dtau105").get_view<const Real**>(),
                isccp_cldtot, isccp_ctptau, modis_ctptau, misr_cthtau, m_cxx_ws);
  Kokkos::fence();
  stop_timer("EAMxx::cosp::main");

  // Mask night values
  start_timer("EAMxx::cosp::night_mask");
  constexpr auto fill_value = constants::fill_value<Real>;
  const int ntau = m_num_tau, nctp = m_num_ctp, ncth = m_num_cth;
  using ExeSpace = typename KokkosTypes<DefaultDevice>::ExeSpace;
  Kokkos::parallel_for(Kokkos::RangePolicy<ExeSpace>(0,m_num_cols), KOKKOS_LAMBDA (const int i) {
    if (sunlit(i) != 0) return;
    isccp_cldtot(i) = fill_value;
    for (int j = 0; j < ntau; j++) {
      for (int k = 0; k < nctp; k++) {
        isccp_ctptau(i,j,k) = fill_value;
        modis_ctptau(i,j,k) = fill_value;
      }
      for (int k = 0; k < ncth; k++) {
        misr_cthtau(i,j,k) = fill_value;
      }
    }
  });
  Kokkos::fence();
  stop_timer("EAMxx::cosp::night_mask");
}

// =========================================================================================
void Cosp::finalize_impl()
{
  // Finalize COSP wrappers
  if (m_cosp_impl == "fortran") {
    CospFunc::finalize();
  }
}

} // namespace scream
