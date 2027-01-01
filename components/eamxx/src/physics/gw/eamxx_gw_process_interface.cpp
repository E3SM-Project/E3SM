#include "gw_functions.hpp"
#include "eamxx_gw_process_interface.hpp"

#include "share/property_checks/field_lower_bound_check.hpp"
#include "share/property_checks/field_within_interval_check.hpp"
#include "share/physics/eamxx_water_loading.hpp"

#include <ekat_assert.hpp>
#include <ekat_units.hpp>

#include <array>

namespace scream
{

/*------------------------------------------------------------------------------------------------*/
GWDrag::GWDrag(const ekat::Comm& comm, const ekat::ParameterList& params)
  : AtmosphereProcess(comm, params) {
  // Nothing to do here
}
/*------------------------------------------------------------------------------------------------*/
void GWDrag::create_requests() {
  using namespace ekat::units;
  using namespace ShortFieldTagsNames;
  constexpr int pack_size = Pack::n;

  m_grid = m_grids_manager->get_grid("physics");

  const auto& grid_name = m_grid->name();
  const auto layout     = m_grid->get_3d_scalar_layout(LEV);

  // retrieve local grid parameters
  m_ncol = m_grid->get_num_local_dofs();
  m_nlev = m_grid->get_num_vertical_levels();
  m_npgw = m_params.get<int>("pgwv") * 2 + 1;

  m_lat = m_grid->get_geometry_data("lat");

  const auto nondim = ekat::units::none;
  const auto m2     = pow(m,2);
  const auto s2     = pow(s,2);
  // const auto K2     = pow(K,2);

  FieldLayout scalar2d     = m_grid->get_2d_scalar_layout();       // 2D variables
  FieldLayout scalar3d_mid = m_grid->get_3d_scalar_layout(LEV);    // 3D variables at mid-levels
  FieldLayout scalar3d_int = m_grid->get_3d_scalar_layout(ILEV);   // 3D variables at interfaces
  FieldLayout vector3d_mid = m_grid->get_3d_vector_layout(LEV,2);  // horiz_wind field

  // Input variables
  add_field<Required>("p_mid",                scalar3d_mid, Pa,     grid_name, pack_size);
  add_field<Required>("p_int",                scalar3d_int, Pa,     grid_name, pack_size);
  add_field<Required>("pseudo_density",       scalar3d_mid, Pa,     grid_name, pack_size);
  add_field<Required>("phis",                 scalar2d,     m2/s2,  grid_name);
  add_field<Required>("landfrac",             scalar2d,     nondim, grid_name);
  add_field<Required>("sgh",                  scalar2d,     nondim, grid_name);
  if (m_params.get<bool>("use_gw_convect", false)) {
    add_field<Required>("deep_conv_t_tend",   scalar3d_mid, K/s,    grid_name, pack_size);
  }

  // Input/Output variables
  add_field <Updated>("T_mid",                scalar3d_mid, K,      grid_name, pack_size);
  add_tracer<Updated>("qv",                   m_grid,       kg/kg,             pack_size);
  add_tracer<Updated>("qc",                   m_grid,       kg/kg,             pack_size);
  add_tracer<Updated>("qi",                   m_grid,       kg/kg,             pack_size);
  add_field <Updated>("horiz_winds",          vector3d_mid, m/s,    grid_name, pack_size);

  // Diagnostic Outputs (only allocated when the corresponding scheme is active)
  if (m_params.get<bool>("use_gw_convect", false)) {
    add_field<Computed>("gw_conv_heating_depth", scalar2d,     1000*m,       grid_name);
    add_field<Computed>("gw_conv_heating_max",   scalar2d,     K/(86400*s),  grid_name);
    add_field<Computed>("gw_conv_tend_u",        scalar3d_mid, m/s/s,       grid_name, pack_size);
    add_field<Computed>("gw_conv_tend_v",        scalar3d_mid, m/s/s,       grid_name, pack_size);
    add_field<Computed>("gw_conv_tend_t",        scalar3d_mid, K/s,         grid_name, pack_size);
  }
  if (m_params.get<bool>("use_gw_frontal", false)) {
    add_field<Computed>("gw_frontal_tend_u", scalar3d_mid, m/s/s, grid_name, pack_size);
    add_field<Computed>("gw_frontal_tend_v", scalar3d_mid, m/s/s, grid_name, pack_size);
    add_field<Computed>("gw_frontal_tend_t", scalar3d_mid, K/s,   grid_name, pack_size);
  }
  if (m_params.get<bool>("use_gw_orographic", false)) {
    add_field<Computed>("gw_oro_tend_u", scalar3d_mid, m/s/s, grid_name, pack_size);
    add_field<Computed>("gw_oro_tend_v", scalar3d_mid, m/s/s, grid_name, pack_size);
    add_field<Computed>("gw_oro_tend_t", scalar3d_mid, K/s,   grid_name, pack_size);
  }


  // Condensate water loading: the condensates for the dry-air mass fraction
  // q_dry = 1 - qv - q_cond (see share/physics/eamxx_water_loading.hpp)
  if (m_params.get<bool>("water_loading", false)) {
    for (const auto& n : m_params.get<std::vector<std::string>>("water_loading_condensates")) {
      if (not is_field_requested(get_field_requests(),n)) {
        add_field<Required>(n, scalar3d_mid, kg/kg, grid_name, pack_size);
      }
    }
  }
}

/*------------------------------------------------------------------------------------------------*/
void GWDrag::initialize_impl (const RunType) {

  // calculate interface reference pressures (on device)
  const auto hyai = m_grid->get_geometry_data("hyai").get_view<const Real*>();
  const auto hybi = m_grid->get_geometry_data("hybi").get_view<const Real*>();
  GWF::view_1d<Real> pref_int("pref_int", hyai.size());
  Kokkos::parallel_for("calculate_pref_int",
    Kokkos::RangePolicy<KT::ExeSpace>(0, hyai.size()),
    KOKKOS_LAMBDA (const int k) {
      pref_int(k) = PC::P0.value * hyai(k) + PC::P0.value * hybi(k);
  });

  GWF::gw_common_init( m_params, m_nlev, pref_int,
                       GWF::GWC::do_molec_diff_default,
                       GWF::GWC::nbot_molec_default,
                       GWF::GWC::ktop_default,
                       GWF::GWC::kwv_default);

  // set convective scheme parameter and lookup table values
  if (GWF::s_common_init.use_gw_convect) {
    // Read the convective GW source-spectrum table ("mfcc") from gw_drag_file.
    std::string gw_drag_file = m_params.get<std::string>("gw_drag_file");
    auto mfcc = GWF::gw_convect_read_mfcc_table( gw_drag_file, m_npgw );
    GWF::gw_convect_init( m_params, pref_int, mfcc );
  }

  // set frontal scheme parameter values
  if (GWF::s_common_init.use_gw_frontal) {
    GWF::gw_front_init( m_params, pref_int );
  }

  // Set property checks for fields in this process
  using Interval = FieldWithinIntervalCheck;
  // using LowerBound = FieldLowerBoundCheck;
  add_postcondition_check<Interval>(get_field_out("T_mid"),       m_grid,100.0,400.0,false);
  add_postcondition_check<Interval>(get_field_out("horiz_winds"), m_grid,-300.0, 300.0,false);

  // print GWD parameters to the log file
  if (this->get_comm().am_i_root()) { GWF::print_params(); }
}

/*------------------------------------------------------------------------------------------------*/
void GWDrag::run_impl (const double dt) {
  using PC = scream::physics::Constants<Real>;
  using TPF = ekat::TeamPolicyFactory<KT::ExeSpace>;
  const int nlev_mid = m_nlev;
  const int nlev_int = m_nlev+1;
  const auto team_policy = TPF::get_default_team_policy(m_ncol, nlev_mid);
  const auto scan_policy = TPF::get_thread_range_parallel_scan_team_policy(m_ncol, nlev_mid);
  // Use one workspace with the biggest size or use two, one for pver, one for pver*2*pgwv?
  WSM wsm( nlev_int*m_npgw, 9, team_policy);
  // Capture host-side static init structs into locals for device lambda capture
  const auto common_init  = GWF::s_common_init;
  const auto convect_init = GWF::s_convect_init;
  const auto front_init   = GWF::s_front_init;
  //----------------------------------------------------------------------------
  // get fields not updated by GWD
  auto m_lat_v = m_lat.get_view<const Real*>();
  const auto& phis        = get_field_in("phis")          .get_view<const Real*>();
  const auto& p_mid       = get_field_in("p_mid")         .get_view<const Real**>();
  const auto& p_int       = get_field_in("p_int")         .get_view<const Real**>();
  const auto& p_del       = get_field_in("pseudo_density").get_view<const Real**>();
  const auto& landfrac    = get_field_in("landfrac")      .get_view<const Real*>();
  const auto& sgh         = get_field_in("sgh")           .get_view<const Real*>();
  GWF::view_2d<const Real> deep_conv_t_tend;
  if (common_init.use_gw_convect) {
    deep_conv_t_tend = get_field_in("deep_conv_t_tend")     .get_view<const Real**>();
  }
  // get fields updated by GWD
  const auto& T_mid       = get_field_out("T_mid")        .get_view<Real**>();
  const auto& qv          = get_field_out("qv")           .get_view<Real**>();
  const auto& qc          = get_field_out("qc")           .get_view<Real**>();
  const auto& qi          = get_field_out("qi")           .get_view<Real**>();
  const auto& hwinds_fld  = get_field_out("horiz_winds");
  const auto& uwind       = hwinds_fld.get_component(0)   .get_view<Real**>();
  const auto& vwind       = hwinds_fld.get_component(1)   .get_view<Real**>();
  // Diagnostic Outputs
  GWF::view_1d<Real> gw_conv_hdepth;
  GWF::view_1d<Real> gw_conv_hmax;
  GWF::view_2d<Real> gw_conv_tend_u, gw_conv_tend_v, gw_conv_tend_t;
  GWF::view_2d<Real> gw_frontal_tend_u, gw_frontal_tend_v, gw_frontal_tend_t;
  GWF::view_2d<Real> gw_oro_tend_u, gw_oro_tend_v, gw_oro_tend_t;
  if (common_init.use_gw_convect) {
    gw_conv_hdepth = get_field_out("gw_conv_heating_depth").get_view<Real*>();
    gw_conv_hmax   = get_field_out("gw_conv_heating_max")  .get_view<Real*>();
    gw_conv_tend_u = get_field_out("gw_conv_tend_u")       .get_view<Real**>();
    gw_conv_tend_v = get_field_out("gw_conv_tend_v")       .get_view<Real**>();
    gw_conv_tend_t = get_field_out("gw_conv_tend_t")       .get_view<Real**>();
  }
  if (common_init.use_gw_frontal) {
    gw_frontal_tend_u = get_field_out("gw_frontal_tend_u").get_view<Real**>();
    gw_frontal_tend_v = get_field_out("gw_frontal_tend_v").get_view<Real**>();
    gw_frontal_tend_t = get_field_out("gw_frontal_tend_t").get_view<Real**>();
  }
  if (common_init.use_gw_orographic) {
    gw_oro_tend_u = get_field_out("gw_oro_tend_u").get_view<Real**>();
    gw_oro_tend_v = get_field_out("gw_oro_tend_v").get_view<Real**>();
    gw_oro_tend_t = get_field_out("gw_oro_tend_t").get_view<Real**>();
  }
  //----------------------------------------------------------------------------
  // create local temporaries to avoid "Implicit capture" warning
  const auto loc_phis      = phis;
  const auto loc_p_mid     = p_mid;
  const auto loc_p_int     = p_int;
  const auto loc_p_del     = p_del;
  // Condensate water loading: R* uses the dry-air mass fraction q_dry (not used if disabled)
  const bool water_loading = m_params.get<bool>("water_loading", false);
  auto loc_q_dry = loc_p_del;
  if (water_loading) {
    compute_q_dry(m_q_dry, m_params.get<std::vector<std::string>>("water_loading_condensates"),
                  [&](const std::string& n) { return get_field_in(n); });
    loc_q_dry = m_q_dry.get_view<const Real**>();
  }
  GWF::view_2d<const Real> loc_deep_conv_t_tend;
  if (common_init.use_gw_convect) {
    loc_deep_conv_t_tend = deep_conv_t_tend;
  }
  auto loc_T_mid       = T_mid;
  auto loc_qv          = qv;
  auto loc_qc          = qc;
  auto loc_qi          = qi;
  auto loc_uwind       = uwind;
  auto loc_vwind       = vwind;
  auto loc_landfrac    = landfrac;
  // Diagnostic Outputs
  auto loc_gw_conv_hdepth     = gw_conv_hdepth;
  auto loc_gw_conv_hmax       = gw_conv_hmax;
  auto loc_gw_oro_tend_u      = gw_oro_tend_u;
  auto loc_gw_oro_tend_v      = gw_oro_tend_v;
  auto loc_gw_oro_tend_t      = gw_oro_tend_t;
  auto loc_gw_conv_tend_u     = gw_conv_tend_u;
  auto loc_gw_conv_tend_v     = gw_conv_tend_v;
  auto loc_gw_conv_tend_t     = gw_conv_tend_t;
  auto loc_gw_frontal_tend_u  = gw_frontal_tend_u;
  auto loc_gw_frontal_tend_v  = gw_frontal_tend_v;
  auto loc_gw_frontal_tend_t  = gw_frontal_tend_t;
  // local temporaries of buffer variables
  auto loc_z_mid       = m_buffer.z_mid;
  auto loc_z_del       = m_buffer.z_del;
  auto loc_z_int       = m_buffer.z_int;
  auto loc_p_del_rcp   = m_buffer.p_del_rcp;
  auto loc_p_int_log   = m_buffer.p_int_log;
  auto loc_T_int       = m_buffer.T_int;
  auto loc_N_mid       = m_buffer.N_mid;
  auto loc_N_int       = m_buffer.N_int;
  auto loc_rho_int     = m_buffer.rho_int;
  auto loc_q_combined  = m_buffer.q_combined;
  auto loc_tau         = m_buffer.tau;
  auto loc_ubm         = m_buffer.ubm;
  auto loc_ubi         = m_buffer.ubi;
  auto loc_c           = m_buffer.c;
  auto loc_kvtt        = m_buffer.kvtt;
  auto loc_dse         = m_buffer.dse;
  auto loc_utgw        = m_buffer.utgw;
  auto loc_vtgw        = m_buffer.vtgw;
  auto loc_ttgw        = m_buffer.ttgw;
  auto loc_qtgw        = m_buffer.qtgw;
  auto loc_gw_tend_u   = m_buffer.gw_tend_u;
  auto loc_gw_tend_v   = m_buffer.gw_tend_v;
  auto loc_gw_tend_t   = m_buffer.gw_tend_t;
  auto loc_gw_tend_q   = m_buffer.gw_tend_q;
  auto loc_taucd       = m_buffer.taucd;
  auto loc_egwdffi     = m_buffer.egwdffi;
  auto loc_gwut        = m_buffer.gwut;
  auto loc_dttdf       = m_buffer.dttdf;
  auto loc_dttke       = m_buffer.dttke;
  //----------------------------------------------------------------------------
  // populate q_combined
  Kokkos::parallel_for(team_policy, KOKKOS_LAMBDA(const KT::MemberType& team) {
    const Int i = team.league_rank();
    const auto qv_i = ekat::subview(loc_qv, i);
    const auto qc_i = ekat::subview(loc_qc, i);
    const auto qi_i = ekat::subview(loc_qi, i);
    Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev_mid), [&] (const int k) {
      loc_q_combined(i,k,0) = qv_i(k);
      loc_q_combined(i,k,1) = qc_i(k);
      loc_q_combined(i,k,2) = qi_i(k);
    });
  });
  //----------------------------------------------------------------------------
  // calculate altitude on interfaces (z_int) and mid-points (z_mid)
  Kokkos::parallel_for(scan_policy, KOKKOS_LAMBDA (const KT::MemberType& team) {
    const int i = team.league_rank();
    const auto p_mid_i = ekat::subview(loc_p_mid, i);
    const auto p_del_i = ekat::subview(loc_p_del, i);
    const auto T_mid_i = ekat::subview(loc_T_mid, i);
    const auto qv_i    = ekat::subview(loc_qv,    i);
    auto z_mid_i = ekat::subview(loc_z_mid, i);
    auto z_del_i = ekat::subview(loc_z_del, i);
    auto z_int_i = ekat::subview(loc_z_int, i);
    auto z_surf = 0.0; // z_mid & z_int are altitude above the surface
    const auto q_dry_i = ekat::subview(loc_q_dry, i);
    PF::calculate_dz(team, p_del_i, p_mid_i, T_mid_i, q_dry_i, qv_i, water_loading, z_del_i);
    team.team_barrier();
    PF::calculate_z_int(team, nlev_mid, z_del_i, z_surf, z_int_i);
    team.team_barrier();
    PF::calculate_z_mid(team, nlev_mid, z_int_i, z_mid_i);
    team.team_barrier();
  });
  //----------------------------------------------------------------------------
  // miscellaneous calculations
  Kokkos::parallel_for(team_policy, KOKKOS_LAMBDA(const KT::MemberType& team) {
    const Int i = team.league_rank();
    const auto T_mid_i = ekat::subview(loc_T_mid, i);
    const auto p_del_i = ekat::subview(loc_p_del, i);
    const auto p_int_i = ekat::subview(loc_p_int, i);
    Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev_mid), [&] (const int k) {
      loc_dse(i,k) = PF::calculate_dse(T_mid_i(k),loc_z_mid(i,k),loc_phis(i));
      loc_p_del_rcp(i,k) = 1.0/p_del_i(k);
    });
    Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev_int), [&] (const int k) {
      loc_p_int_log(i,k) = Kokkos::log(p_int_i(k));
    });
  });
  //----------------------------------------------------------------------------
  // initialize output tendencies
  Kokkos::deep_copy(loc_gw_tend_u,0.0);
  Kokkos::deep_copy(loc_gw_tend_v,0.0);
  Kokkos::deep_copy(loc_gw_tend_t,0.0);
  Kokkos::deep_copy(loc_gw_tend_q,0.0);
  // initialize diagnostic output
  if (common_init.use_gw_convect) {
    Kokkos::deep_copy(loc_gw_conv_hdepth, 0.0);
    Kokkos::deep_copy(loc_gw_conv_hmax,   0.0);
    Kokkos::deep_copy(loc_gw_conv_tend_u, 0.0);
    Kokkos::deep_copy(loc_gw_conv_tend_v, 0.0);
    Kokkos::deep_copy(loc_gw_conv_tend_t, 0.0);
  }
  if (common_init.use_gw_frontal) {
    Kokkos::deep_copy(loc_gw_frontal_tend_u, 0.0);
    Kokkos::deep_copy(loc_gw_frontal_tend_v, 0.0);
    Kokkos::deep_copy(loc_gw_frontal_tend_t, 0.0);
  }
  if (common_init.use_gw_orographic) {
    Kokkos::deep_copy(loc_gw_oro_tend_u, 0.0);
    Kokkos::deep_copy(loc_gw_oro_tend_v, 0.0);
    Kokkos::deep_copy(loc_gw_oro_tend_t, 0.0);
  }
  // initialize intermediate per-source tendency and diffusivity buffers;
  // gw_drag_prof may not write all levels (e.g., above the source level),
  // so uninitialized memory would corrupt the accumulation into gw_tend_*
  Kokkos::deep_copy(loc_tau,  0.0);
  Kokkos::deep_copy(loc_utgw, 0.0);
  Kokkos::deep_copy(loc_vtgw, 0.0);
  Kokkos::deep_copy(loc_ttgw, 0.0);
  Kokkos::deep_copy(loc_gwut, 0.0);
  Kokkos::deep_copy(loc_qtgw, 0.0);
  Kokkos::deep_copy(loc_kvtt, 0.0);
  //----------------------------------------------------------------------------
  // Compute profiles of background state
  // Capture host-side constants into local variables for device lambda capture
  constexpr Real cpair     = PC::Cpair.value;
  constexpr Real inv_cpair = 1.0 / PC::Cpair.value;
  Kokkos::parallel_for(team_policy, KOKKOS_LAMBDA(const KT::MemberType& team) {
    const Int i = team.league_rank();
    // Get single-column subviews of all inputs
    const auto T_mid_s   = ekat::subview(loc_T_mid,  i);
    const auto p_mid_s   = ekat::subview(loc_p_mid,  i);
    const auto p_int_s   = ekat::subview(loc_p_int,  i);
    const auto T_int_s   = ekat::subview(loc_T_int,  i);
    // Slice to exclude padding: mid levels = [0, nlev_mid), int levels = [0, nlev_int)
    // note we might not need this after eliminating the use of packs here
    const auto T_mid_i   = Kokkos::subview(T_mid_s,   Kokkos::pair<int, int>{0, nlev_mid});
    const auto p_mid_i   = Kokkos::subview(p_mid_s,   Kokkos::pair<int, int>{0, nlev_mid});
    const auto p_int_i   = Kokkos::subview(p_int_s,   Kokkos::pair<int, int>{0, nlev_int});
    const auto T_int_i   = Kokkos::subview(T_int_s,   Kokkos::pair<int, int>{0, nlev_int});
    const auto N_mid_i   = ekat::subview(loc_N_mid,  i);
    const auto N_int_i   = ekat::subview(loc_N_int,  i);
    const auto rho_int_i = ekat::subview(loc_rho_int,i);
    // compute profiles
    GWF::gw_prof(team, nlev_mid, cpair, T_mid_i, p_mid_i, p_int_i,
                 rho_int_i, T_int_i, N_mid_i, N_int_i);
  });

  //----------------------------------------------------------------------------
  // Calculate local molecular diffusivity
  // NOTE - if we need moelcular diffusion then this is where we would calculate
  // the local diffusivity. However, the molecular viscosity coefficient increases
  // exponentially with altitude, so this process become increasingly important
  // in thermal conduction, species transport, and momentum damping at higher
  // altitudes. The critical altitude is the homopause/turbopause, where the molecular
  // diffusion/viscosity becomes comparable with turbulence diffusion, and is
  // dominant above. So for model tops above 100 km molecular diffusion/viscosity
  // is needed (i.e. WACCM), but currently this is not a priority for EAMxx.
  // if (do_molec_diff) { ??? }
  //----------------------------------------------------------------------------
  // Calculate GW tendencies
  Kokkos::parallel_for(team_policy, KOKKOS_LAMBDA(const KT::MemberType& team) {
    const Int i = team.league_rank();

    const Real landfrac_i = loc_landfrac(i);
    // m_lat_v is in degrees, but GW routines expect radians 
    const Real lat_i = m_lat_v(i) * (PC::Pi / 180.0);

    // Get single-column subviews of all inputs
    const auto uwind_i      = ekat::subview(loc_uwind, i);
    const auto vwind_i      = ekat::subview(loc_vwind, i);
    const auto T_mid_i      = ekat::subview(loc_T_mid, i);
    const auto T_int_i      = ekat::subview(loc_T_int, i);
    const auto p_mid_i      = ekat::subview(loc_p_mid, i);
    const auto p_int_i      = ekat::subview(loc_p_int, i);
    const auto p_del_i      = ekat::subview(loc_p_del, i);
    const auto p_del_rcp_i  = ekat::subview(loc_p_del_rcp, i);
    const auto p_int_log_i  = ekat::subview(loc_p_int_log, i);
    const auto z_mid_i      = ekat::subview(loc_z_mid, i);
    const auto N_mid_i      = ekat::subview(loc_N_mid, i);
    const auto N_int_i      = ekat::subview(loc_N_int, i);
    const auto rho_int_i    = ekat::subview(loc_rho_int,i);
    const auto tau_i        = ekat::subview(loc_tau, i);
    const auto ubm_i        = ekat::subview(loc_ubm, i);
    const auto ubi_i        = ekat::subview(loc_ubi, i);
    const auto c_i          = ekat::subview(loc_c, i);
    const auto kvtt_i       = ekat::subview(loc_kvtt, i);
    const auto dse_i        = ekat::subview(loc_dse, i);
    const auto utgw_i       = ekat::subview(loc_utgw, i);
    const auto vtgw_i       = ekat::subview(loc_vtgw, i);
    const auto ttgw_i       = ekat::subview(loc_ttgw, i);
    const auto qtgw_i       = ekat::subview(loc_qtgw, i);
    const auto gw_tend_u_i  = ekat::subview(loc_gw_tend_u, i);
    const auto gw_tend_v_i  = ekat::subview(loc_gw_tend_v, i);
    const auto gw_tend_t_i  = ekat::subview(loc_gw_tend_t, i);
    const auto gw_tend_q_i  = ekat::subview(loc_gw_tend_q, i);
    const auto taucd_i      = ekat::subview(loc_taucd, i);
    const auto egwdffi_i    = ekat::subview(loc_egwdffi, i);
    const auto gwut_i       = ekat::subview(loc_gwut, i);
    const auto dttdf_i      = ekat::subview(loc_dttdf, i);
    const auto dttke_i      = ekat::subview(loc_dttke, i);
    const auto q_2d         = ekat::subview(loc_q_combined, i);

    Int src_lev;    // level index of gravity wave source
    Int tnd_lev;    // lowest level index where tendencies are allowed
    Real xv;        // zonal unit vector of source wind
    Real yv;        // meridional unit vector of source wind
    
    //--------------------------------------------------------------------------
    // Convective gravity waves (Beres scheme)
    if (common_init.use_gw_convect) {

      const auto deep_conv_t_tend_i = ekat::subview(loc_deep_conv_t_tend, i);
      const auto gw_conv_tend_u_i   = ekat::subview(loc_gw_conv_tend_u, i);
      const auto gw_conv_tend_v_i   = ekat::subview(loc_gw_conv_tend_v, i);
      const auto gw_conv_tend_t_i   = ekat::subview(loc_gw_conv_tend_t, i);

      // Determine convective wave sources
      GWF::gw_beres_src(team, wsm.get_workspace(team), common_init, convect_init,
                        nlev_mid, common_init.pgwv, lat_i,
                        uwind_i, vwind_i, deep_conv_t_tend_i, z_mid_i,
                        convect_init.gw_convect_hcf,
                        convect_init.gw_convect_hdepth_scale,
                        convect_init.gw_convect_hdepth_min,
                        convect_init.gw_convect_storm_speed_min,
                        convect_init.use_gw_convect_old,
                        src_lev, tnd_lev, tau_i, ubm_i, ubi_i, xv, yv, c_i,
                        loc_gw_conv_hdepth(i), loc_gw_conv_hmax(i));

      // Solve for the drag profile with convective sources
      GWF::gw_drag_prof(team, wsm.get_workspace(team), common_init,
                        nlev_mid, common_init.pgwv, src_lev, tnd_lev, tnd_lev,
                        common_init.do_taper, dt, lat_i,
                        T_mid_i, T_int_i, p_mid_i, p_int_i,
                        p_del_i, p_del_rcp_i, p_int_log_i, rho_int_i,
                        N_mid_i, N_int_i, ubm_i, ubi_i, xv, yv,
                        convect_init.gw_convect_eff,
                        c_i, kvtt_i, q_2d, dse_i, tau_i,
                        utgw_i, vtgw_i, ttgw_i, qtgw_i,
                        taucd_i, egwdffi_i, gwut_i, dttdf_i, dttke_i);

      // add convective tendencies to aggregate output tendencies
      Kokkos::parallel_for(Kokkos::TeamVectorRange(team, 0, nlev_mid), [&] (const int k) {
        gw_tend_u_i(k)   += utgw_i(k);
        gw_tend_v_i(k)   += vtgw_i(k);
        gw_tend_t_i(k)   += ttgw_i(k);
        gw_tend_q_i(k,0) += qtgw_i(k,0);
        gw_tend_q_i(k,1) += qtgw_i(k,1);
        gw_tend_q_i(k,2) += qtgw_i(k,2);
        gw_conv_tend_u_i(k) = utgw_i(k);
        gw_conv_tend_v_i(k) = vtgw_i(k);
        gw_conv_tend_t_i(k) = ttgw_i(k) * inv_cpair;
      });

      // Momentum & energy conservation for convective tendencies
      GWF::momentum_energy_conservation(team, nlev_mid, tnd_lev, dt,
                                        taucd_i, p_int_i, p_del_i, uwind_i, vwind_i,
                                        gw_tend_u_i, gw_tend_v_i, gw_tend_t_i,
                                        utgw_i, vtgw_i, ttgw_i );

    } // use_gw_convect

    //--------------------------------------------------------------------------
    // Frontally generated gravity waves
    if (common_init.use_gw_frontal) {

      // NOTE the call to gw_cm_src() below is a placeholder that will be
      // filled in later when the fronotogensis calculation is active

      // // Determine frontal wave sources
      // GWF::gw_cm_src();

      const auto gw_frontal_tend_u_i = ekat::subview(loc_gw_frontal_tend_u, i);
      const auto gw_frontal_tend_v_i = ekat::subview(loc_gw_frontal_tend_v, i);
      const auto gw_frontal_tend_t_i = ekat::subview(loc_gw_frontal_tend_t, i);

      // Solve for the drag profile with frontal sources
      GWF::gw_drag_prof(team, wsm.get_workspace(team), common_init,
                        nlev_mid, common_init.pgwv, src_lev, tnd_lev, tnd_lev,
                        common_init.do_taper, dt, lat_i,
                        T_mid_i, T_int_i, p_mid_i, p_int_i,
                        p_del_i, p_del_rcp_i, p_int_log_i, rho_int_i,
                        N_mid_i, N_int_i, ubm_i, ubi_i, xv, yv,
                        front_init.gw_frontal_eff,
                        c_i, kvtt_i, q_2d, dse_i, tau_i,
                        utgw_i, vtgw_i, ttgw_i, qtgw_i,
                        taucd_i, egwdffi_i, gwut_i, dttdf_i, dttke_i);

      // add frontal tendencies to aggregate output tendencies
      Kokkos::parallel_for(Kokkos::TeamVectorRange(team, 0, nlev_mid), [&] (const int k) {
        gw_tend_u_i(k)   += utgw_i(k);
        gw_tend_v_i(k)   += vtgw_i(k);
        gw_tend_t_i(k)   += ttgw_i(k);
        gw_tend_q_i(k,0) += qtgw_i(k,0);
        gw_tend_q_i(k,1) += qtgw_i(k,1);
        gw_tend_q_i(k,2) += qtgw_i(k,2);
        gw_frontal_tend_u_i(k) = utgw_i(k);
        gw_frontal_tend_v_i(k) = vtgw_i(k);
        gw_frontal_tend_t_i(k) = ttgw_i(k) * inv_cpair;
      });

      // Momentum & energy conservation for frontal tendencies
      GWF::momentum_energy_conservation(team, nlev_mid, tnd_lev, dt,
                                        taucd_i, p_int_i, p_del_i, uwind_i, vwind_i,
                                        gw_tend_u_i, gw_tend_v_i, gw_tend_t_i,
                                        utgw_i, vtgw_i, ttgw_i );

    } // use_gw_frontal

    //--------------------------------------------------------------------------
    // Orographic stationary gravity waves
    if (common_init.use_gw_orographic) {

      const auto gw_oro_tend_u_i = ekat::subview(loc_gw_oro_tend_u, i);
      const auto gw_oro_tend_v_i = ekat::subview(loc_gw_oro_tend_v, i);
      const auto gw_oro_tend_t_i = ekat::subview(loc_gw_oro_tend_t, i);

      // Orographic waves have no spectrum (only c=0), so use pgwv=0 as in EAM
      constexpr Int oro_pgwv = 0;

      // Determine the orographic wave source
      GWF::gw_oro_src(team, common_init, nlev_mid, oro_pgwv,
                      uwind_i, vwind_i, T_mid_i, sgh(i),
                      p_mid_i, p_int_i, p_del_i, z_mid_i, N_mid_i,
                      src_lev, tnd_lev,
                      tau_i, ubm_i, ubi_i, xv, yv, c_i );

      // Solve for the drag profile with orographic sources
      GWF::gw_drag_prof(team, wsm.get_workspace(team), common_init,
                        nlev_mid, oro_pgwv, src_lev, tnd_lev, tnd_lev,
                        common_init.do_taper, dt, lat_i,
                        T_mid_i, T_int_i, p_mid_i, p_int_i,
                        p_del_i, p_del_rcp_i, p_int_log_i, rho_int_i,
                        N_mid_i, N_int_i, ubm_i, ubi_i, xv, yv,
                        common_init.gw_orographic_eff,
                        c_i, kvtt_i, q_2d, dse_i, tau_i,
                        utgw_i, vtgw_i, ttgw_i, qtgw_i,
                        taucd_i, egwdffi_i, gwut_i, dttdf_i, dttke_i );

      // add tendencies to aggregate output tendencies
      Kokkos::parallel_for(Kokkos::TeamVectorRange(team, 0, nlev_mid), [&] (const int k) {
        gw_tend_u_i(k)   += utgw_i(k)   * landfrac_i;
        gw_tend_v_i(k)   += vtgw_i(k)   * landfrac_i;
        gw_tend_t_i(k)   += ttgw_i(k)   * landfrac_i;
        gw_tend_q_i(k,0) += qtgw_i(k,0) * landfrac_i;
        gw_tend_q_i(k,1) += qtgw_i(k,1) * landfrac_i;
        gw_tend_q_i(k,2) += qtgw_i(k,2) * landfrac_i;
        gw_oro_tend_u_i(k) = utgw_i(k) * landfrac_i;
        gw_oro_tend_v_i(k) = vtgw_i(k) * landfrac_i;
        gw_oro_tend_t_i(k) = ttgw_i(k) * inv_cpair * landfrac_i;
      });

      // GW energy fixer for orographic waves
      Real dE = 0;
      Kokkos::parallel_reduce(Kokkos::TeamVectorRange(team, 0, nlev_mid), [&] (const int k, Real& lsum) {
        lsum -= p_del_i(k) * ( gw_tend_u_i(k) * (uwind_i(k) + gw_tend_u_i(k) * GWF::GWC::half * dt)
                              +gw_tend_v_i(k) * (vwind_i(k) + gw_tend_v_i(k) * GWF::GWC::half * dt)
                              +gw_tend_t_i(k));
      }, Kokkos::Sum<Real>(dE));

      dE /= (p_int_i(nlev_mid) - p_int_i(0));

      Kokkos::parallel_for(Kokkos::TeamVectorRange(team, 0, nlev_mid), [&] (const int k) {
        gw_tend_t_i(k) += dE;
      });

    } // use_gw_orographic

  });

  //----------------------------------------------------------------------------
  // Convert the tendencies for the dry constituents to dry air basis

  // The fortran version used the conversion below - but since the constituent
  // tendencies only use the first 3 tracers (vapor, cloud liquid, cloud ice)
  // we can skip this step, and just note in the usage changes in the future

  // do m = 1, pcnst
  //    if (cnst_type(m).eq.'dry') then
  //       do k = 1, pver
  //          do i = 1, ncol
  //             ptend%q(i,k,m) = ptend%q(i,k,m)*state1%pdel(i,k)/state1%pdeldry(i,k)

  //----------------------------------------------------------------------------
  // update prognostic fields
  Kokkos::parallel_for(team_policy, KOKKOS_LAMBDA(const KT::MemberType& team) {
    const Int i = team.league_rank();
    const auto uwind_i = ekat::subview(loc_uwind, i);
    const auto vwind_i = ekat::subview(loc_vwind, i);
    const auto T_mid_i = ekat::subview(loc_T_mid, i);
    const auto qv_i    = ekat::subview(loc_qv, i);
    const auto qc_i    = ekat::subview(loc_qc, i);
    const auto qi_i    = ekat::subview(loc_qi, i);
    Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev_mid), [&] (const int k) {
      uwind_i(k) += loc_gw_tend_u(i,k) * dt;
      vwind_i(k) += loc_gw_tend_v(i,k) * dt;
      T_mid_i(k) += loc_gw_tend_t(i,k) * inv_cpair * dt;
      qv_i(k)    += loc_gw_tend_q(i,k,0) * dt;
      qc_i(k)    += loc_gw_tend_q(i,k,1) * dt;
      qi_i(k)    += loc_gw_tend_q(i,k,2) * dt;
    });
  });

}
/*------------------------------------------------------------------------------------------------*/
size_t GWDrag::requested_buffer_size_in_bytes() const
{
  const int nlev_mid = m_nlev;
  const int nlev_int = m_nlev+1;
  constexpr int pcnst = Buffer::pcnst;
  size_t gw_buffer_size = 0;

  gw_buffer_size += Buffer::num_3d_int_gw_views * m_ncol * nlev_int * m_npgw;
  gw_buffer_size += Buffer::num_3d_int_cd_views * m_ncol * nlev_int * 4;
  gw_buffer_size += Buffer::num_3d_mid_pc_views * m_ncol * nlev_mid * pcnst;
  gw_buffer_size += Buffer::num_3d_mid_gw_views * m_ncol * nlev_mid * m_npgw;
  gw_buffer_size += Buffer::num_2d_mid_views    * m_ncol * nlev_mid;
  gw_buffer_size += Buffer::num_2d_int_views    * m_ncol * nlev_int;
  gw_buffer_size += Buffer::num_2d_pgw_views    * m_ncol * m_npgw;

  return gw_buffer_size*sizeof(Real);
}
/*------------------------------------------------------------------------------------------------*/
void GWDrag::init_buffers(const ATMBufferManager &buffer_manager)
{
  auto buffer_chk = ( buffer_manager.allocated_bytes() >= requested_buffer_size_in_bytes() );
  EKAT_REQUIRE_MSG(buffer_chk,"Error! Buffers size not sufficient.\n");
  //----------------------------------------------------------------------------
  auto mem = reinterpret_cast<Real*>(buffer_manager.get_memory());
  const int nlev_mid = m_nlev;
  const int nlev_int = m_nlev+1;
  constexpr int pcnst = Buffer::pcnst;
  //----------------------------------------------------------------------------
  uview_3d* buffer_3d_int_view_ptrs[Buffer::num_3d_int_gw_views] = {
    &m_buffer.tau
  };
  for (int i=0; i<Buffer::num_3d_int_gw_views; ++i) {
    *buffer_3d_int_view_ptrs[i] = uview_3d(mem, m_ncol, m_npgw, nlev_int);
    mem += buffer_3d_int_view_ptrs[i]->size();
  }
  //----------------------------------------------------------------------------
  uview_3d* buffer_3d_cd_int_view_ptrs[Buffer::num_3d_int_cd_views] = {
    &m_buffer.taucd
  };
  for (int i=0; i<Buffer::num_3d_int_cd_views; ++i) {
    *buffer_3d_cd_int_view_ptrs[i] = uview_3d(mem, m_ncol, nlev_int, 4);
    mem += buffer_3d_cd_int_view_ptrs[i]->size();
  }
  //----------------------------------------------------------------------------
  uview_3d* buffer_3d_pcnst_view_ptrs[Buffer::num_3d_mid_pc_views] = {
    &m_buffer.q_combined,
    &m_buffer.qtgw,
    &m_buffer.gw_tend_q
  };
  for (int i=0; i<Buffer::num_3d_mid_pc_views; ++i) {
    *buffer_3d_pcnst_view_ptrs[i] = uview_3d(mem, m_ncol, nlev_mid, pcnst);
    mem += buffer_3d_pcnst_view_ptrs[i]->size();
  }
  //----------------------------------------------------------------------------
  uview_3d* buffer_3d_pgw_view_ptrs[Buffer::num_3d_mid_gw_views] = {
    &m_buffer.gwut
  };
  for (int i=0; i<Buffer::num_3d_mid_gw_views; ++i) {
    *buffer_3d_pgw_view_ptrs[i] = uview_3d(mem, m_ncol, nlev_mid, m_npgw);
    mem += buffer_3d_pgw_view_ptrs[i]->size();
  }
  //----------------------------------------------------------------------------
  uview_2d* buffer_2d_mid_view_ptrs[Buffer::num_2d_mid_views] = {
    &m_buffer.z_del,
    &m_buffer.z_mid,
    &m_buffer.N_mid,
    &m_buffer.ubm,
    &m_buffer.dse,
    &m_buffer.utgw,
    &m_buffer.vtgw,
    &m_buffer.ttgw,
    &m_buffer.gw_tend_u,
    &m_buffer.gw_tend_v,
    &m_buffer.gw_tend_t,
    &m_buffer.dttdf,
    &m_buffer.dttke,
    &m_buffer.p_del_rcp
  };
  for (int i=0; i<Buffer::num_2d_mid_views; ++i) {
    *buffer_2d_mid_view_ptrs[i] = uview_2d(mem, m_ncol, nlev_mid);
    mem += buffer_2d_mid_view_ptrs[i]->size();
  }
  //----------------------------------------------------------------------------
  uview_2d* buffer_2d_int_view_ptrs[Buffer::num_2d_int_views] = {
    &m_buffer.z_int,
    &m_buffer.T_int,
    &m_buffer.N_int,
    &m_buffer.rho_int,
    &m_buffer.kvtt,
    &m_buffer.ubi,
    &m_buffer.egwdffi,
    &m_buffer.p_int_log
  };
  for (int i=0; i<Buffer::num_2d_int_views; ++i) {
    *buffer_2d_int_view_ptrs[i] = uview_2d(mem, m_ncol, nlev_int);
    mem += buffer_2d_int_view_ptrs[i]->size();
  }
  //----------------------------------------------------------------------------
  uview_2d* buffer_2d_pgw_view_ptrs[Buffer::num_2d_pgw_views] = {
    &m_buffer.c
  };
  for (int i=0; i<Buffer::num_2d_pgw_views; ++i) {
    *buffer_2d_pgw_view_ptrs[i] = uview_2d(mem, m_ncol, m_npgw);
    mem += buffer_2d_pgw_view_ptrs[i]->size();
  }
  //----------------------------------------------------------------------------
  // size_t used_mem = (reinterpret_cast<Real*>(mem) - buffer_manager.get_memory())*sizeof(Real);
  size_t used_mem = (mem - buffer_manager.get_memory())*sizeof(Real);
  EKAT_REQUIRE_MSG(used_mem == requested_buffer_size_in_bytes(),
                   "Error! Used memory != requested memory for GWDrag.");
}
/*------------------------------------------------------------------------------------------------*/
void GWDrag::finalize_impl ()
{
  GWF::gw_finalize();
}
/*------------------------------------------------------------------------------------------------*/
} // namespace scream
