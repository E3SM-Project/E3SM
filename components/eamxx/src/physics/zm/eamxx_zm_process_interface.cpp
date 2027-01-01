#include "share/property_checks/field_lower_bound_check.hpp"
#include "share/property_checks/field_within_interval_check.hpp"

#include "eamxx_zm_process_interface.hpp"
#include "share/physics/physics_constants.hpp"
#include "share/util/eamxx_timing.hpp"
#include "share/physics/eamxx_water_loading.hpp"

#include <ekat_assert.hpp>
#include <ekat_team_policy_utils.hpp>
#include <ekat_reduction_utils.hpp>

#include <mpi.h> // Include the MPI header for special print statement diagnostics

namespace scream
{

/*------------------------------------------------------------------------------------------------*/
// Constructor for the ZMDeepConvection interface
ZMDeepConvection::ZMDeepConvection( const ekat::Comm& comm,
                                    const ekat::ParameterList& params)
 : AtmosphereProcess(comm,params)
{
  // Anything that can be initialized without grid information can be initialized here.
}

/*------------------------------------------------------------------------------------------------*/
void ZMDeepConvection::create_requests ()
{
  using namespace ekat::units;
  using namespace ShortFieldTagsNames;

  constexpr int pack_size = Pack::n;

  // set runtime options
  ZMF::s_zm_opts.load_runtime_options(m_params);

  m_grid = m_grids_manager->get_grid("physics");

  const auto& grid_name = m_grid->name();
  const auto layout = m_grid->get_3d_scalar_layout(LEV);

  // retrieve local grid parameters
  m_ncol = m_grid->get_num_local_dofs();
  m_nlev = m_grid->get_num_vertical_levels();

  const auto m2 = pow(m,2);
  const auto s2 = pow(s,2);
  const auto K2 = pow(K,2);

  FieldLayout scalar2d     = m_grid->get_2d_scalar_layout();       // 2D variables
  FieldLayout scalar3d_mid = m_grid->get_3d_scalar_layout(LEV);    // 3D variables at mid-levels
  FieldLayout scalar3d_int = m_grid->get_3d_scalar_layout(ILEV);   // 3D variables at interfaces
  FieldLayout vector3d_mid = m_grid->get_3d_vector_layout(LEV,2);  // horiz_wind field

  // Input variables
  add_field<Required>("p_mid",                scalar3d_mid, Pa,    grid_name, pack_size);
  add_field<Required>("p_int",                scalar3d_int, Pa,    grid_name, pack_size);
  add_field<Required>("pseudo_density",       scalar3d_mid, Pa,    grid_name, pack_size);
  add_field<Required>("phis",                 scalar2d    , m2/s2, grid_name);
  add_field<Required>("omega",                scalar3d_mid, Pa/s,  grid_name, pack_size);
  add_field<Required>("cldfrac_tot",          scalar3d_mid, none,  grid_name, pack_size);
  add_field<Required>("pbl_height",           scalar2d    , m,     grid_name);
  add_field<Required>("landfrac",             scalar2d    , none,  grid_name);
  add_field<Required>("thl_sec",              scalar3d_int, K2,    grid_name, pack_size); // thetal variance for PBL temperature perturbation

  // Input/Output variables
  add_field <Updated>("T_mid",                scalar3d_mid, K,      grid_name, pack_size);
  add_tracer<Updated>("qv",                   m_grid,       kg/kg,             pack_size);
  add_tracer<Updated>("qc",                   m_grid,       kg/kg,             pack_size);
  add_tracer<Updated>("qi",                   m_grid,       kg/kg,             pack_size);
  add_tracer<Updated>("nc",                   m_grid,       1/kg,              pack_size);
  add_tracer<Updated>("ni",                   m_grid,       1/kg,              pack_size);
  add_field <Updated>("horiz_winds",          vector3d_mid, m/s,    grid_name, pack_size);

  // Output variables
  add_field <Updated>("precip_liq_surf_mass", scalar2d,     kg/m2,  grid_name, "ACCUMULATED");
  add_field <Updated>("precip_ice_surf_mass", scalar2d,     kg/m2,  grid_name, "ACCUMULATED");

  // T/qv from previous time step for DCAPE
  add_field<Updated>("zm_t_prev",             scalar3d_mid, K,      grid_name, pack_size);
  add_field<Updated>("zm_q_prev",             scalar3d_mid, kg/kg,  grid_name, pack_size);

  // temperature tendency needed for convective GWD scheme
  add_field<Computed>("deep_conv_t_tend",            scalar3d_mid, K/s,    grid_name, pack_size);

  // Diagnostic Outputs
  add_field<Computed>("zm_prec",              scalar2d,     m/s,    grid_name);
  add_field<Computed>("zm_snow",              scalar2d,     m/s,    grid_name);
  add_field<Computed>("zm_cape",              scalar2d,     J/kg,   grid_name);
  add_field<Computed>("zm_dcape",             scalar2d,   J/kg/s,   grid_name);
  add_field<Computed>("zm_activity",          scalar2d,     none,   grid_name);
  add_field<Computed>("zm_cldtop_klev",       scalar2d,     none,   grid_name);
  add_field<Computed>("zm_msemax_klev",       scalar2d,     none,   grid_name);

  add_field<Computed>("zm_detr_qc",           scalar3d_mid, kg/kg/s,grid_name, pack_size);
  add_field<Computed>("zm_detr_qi",           scalar3d_mid, kg/kg/s,grid_name, pack_size);
  add_field<Computed>("zm_detr_nc",           scalar3d_mid, 1/kg/s, grid_name, pack_size);
  add_field<Computed>("zm_detr_ni",           scalar3d_mid, 1/kg/s, grid_name, pack_size);

  add_field<Computed>("zm_mass_flux_int",     scalar3d_int, kg/m2/s,grid_name, pack_size);
  add_field<Computed>("zm_mflx_up",           scalar3d_mid, kg/m2/s,grid_name, pack_size);
  add_field<Computed>("zm_entr_up",           scalar3d_mid, 1/s,    grid_name, pack_size);
  add_field<Computed>("zm_detr_up",           scalar3d_mid, 1/s,    grid_name, pack_size);
  add_field<Computed>("zm_mflx_dn",           scalar3d_mid, kg/m2/s,grid_name, pack_size);
  add_field<Computed>("zm_entr_dn",           scalar3d_mid, 1/s,    grid_name, pack_size);

  // Fields needed by MAM wetscav for aerosol convective processing
  add_field<Computed>("zm_rain_prod",          scalar3d_mid, kg/kg/s,grid_name, pack_size);  // rain production rate (rprddp)
  add_field<Computed>("zm_icw_liq",            scalar3d_mid, kg/kg,  grid_name, pack_size);  // in-cloud liquid water (icwmrdp)

  add_field<Computed>("mcsp_ds_out",          scalar3d_mid, K/s,    grid_name, pack_size);
  add_field<Computed>("mcsp_dq_out",          scalar3d_mid, kg/kg/s,grid_name, pack_size);
  add_field<Computed>("mcsp_du_out",          scalar3d_mid, m/s/s,  grid_name, pack_size);
  add_field<Computed>("mcsp_dv_out",          scalar3d_mid, m/s/s,  grid_name, pack_size);
  add_field<Computed>("mcsp_freq",            scalar2d,     none,   grid_name);
  add_field<Computed>("mcsp_shear",           scalar2d,     m/s,    grid_name);
  add_field<Computed>("zm_depth",             scalar2d,     Pa,     grid_name);

  add_field<Computed>("evap_ds_out",          scalar3d_mid, K/s,    grid_name, pack_size);
  add_field<Computed>("evap_dq_out",          scalar3d_mid, kg/kg/s,grid_name, pack_size);

  // autoconversion (c0) scaling diagnostics (always computed, even if scaling is disabled)
  add_field<Computed>("zm_c0_sat_frac",       scalar2d,     none,   grid_name);
  add_field<Computed>("zm_c0_rh_fac",         scalar2d,     none,   grid_name);
  add_field<Computed>("zm_c0_eff",            scalar3d_mid, 1/m,    grid_name, pack_size);

  // Condensate water loading: the condensates for the dry-air mass fraction
  // q_dry = 1 - qv - q_cond (see share/physics/eamxx_water_loading.hpp)
  if (m_params.get<bool>("water_loading", false)) {
    for (const auto& n : m_params.get<std::vector<std::string>>("water_loading_condensates")) {
      if (not is_field_requested(get_field_requests(),n)) {
        add_field<Required>(n, scalar3d_mid, kg/kg, grid_name, pack_size);
      }
    }
  }
} // ZMDeepConvection::create_requests

/*------------------------------------------------------------------------------------------------*/
void ZMDeepConvection::initialize_impl (const RunType)
{
  // Set property checks for fields in this process
  add_invariant_check<FieldWithinIntervalCheck>(get_field_out("T_mid"),m_grid,100.0,500.0,false);
  add_invariant_check<FieldWithinIntervalCheck>(get_field_out("qv"),m_grid,1e-13,0.2,true);

  add_postcondition_check<FieldWithinIntervalCheck>(get_field_out("qc"),m_grid,0.0,0.1,false);
  add_postcondition_check<FieldWithinIntervalCheck>(get_field_out("qi"),m_grid,0.0,0.1,false);
  add_postcondition_check<FieldWithinIntervalCheck>(get_field_out("nc"),m_grid,0.0,1.e12,false);
  add_postcondition_check<FieldWithinIntervalCheck>(get_field_out("ni"),m_grid,0.0,1.e12,false);

  add_postcondition_check<FieldLowerBoundCheck>(get_field_out("precip_liq_surf_mass"),m_grid,0.0,false);
  add_postcondition_check<FieldLowerBoundCheck>(get_field_out("precip_ice_surf_mass"),m_grid,0.0,false);

  //----------------------------------------------------------------------------
  ZMF::s_zm_opts.set_limcnv(m_grid);
  if (this->get_comm().am_i_root()) ZMF::s_zm_opts.print();

  //----------------------------------------------------------------------------
  // mcsp_shear is undefined where the surface is above the storm reference level
  // (e.g. Tibetan Plateau, Antarctica), so mask those columns for output. The
  // mask starts invalid so the field stays masked if the shear is never computed.
  auto& mcsp_shear_f = get_field_out("mcsp_shear");
  mcsp_shear_f.create_valid_mask(Field::MaskInit::Invalid);
} // ZMDeepConvection::initialize_impl

/*------------------------------------------------------------------------------------------------*/
void ZMDeepConvection::run_impl (const double dt_in)
{
  // time step in model precision, so tendency updates stay in Real
  const Real dt = dt_in;
  const int nlev_mid = m_nlev;
  const int nlev_int = m_nlev+1;

  auto ts_start      = start_of_step_ts();
  bool is_first_step = (ts_start.get_num_steps()==0);

  using TPF = ekat::TeamPolicyFactory<KT::ExeSpace>;
  const auto team_policy = TPF::get_default_team_policy(m_ncol, nlev_mid);
  const auto scan_policy = TPF::get_thread_range_parallel_scan_team_policy(m_ncol, nlev_mid);

  auto zm_opts = ZMF::s_zm_opts;
  //----------------------------------------------------------------------------
  // get fields

  // variables not updated by ZM
  zm_input.phis        = get_field_in("phis")          .get_view<const Real*>();
  zm_input.landfrac    = get_field_in("landfrac")      .get_view<const Real*>();
  zm_input.pblh        = get_field_in("pbl_height")    .get_view<const Real*>();
  zm_input.p_mid       = get_field_in("p_mid")         .get_view<const Real**>();
  zm_input.p_int       = get_field_in("p_int")         .get_view<const Real**>();
  zm_input.p_del       = get_field_in("pseudo_density").get_view<const Real**>();
  zm_input.omega       = get_field_in("omega")         .get_view<const Real**>();
  zm_input.cldfrac     = get_field_in("cldfrac_tot")   .get_view<const Real**>();
  zm_input.thl_sec     = get_field_in("thl_sec")       .get_view<const Real**>();

  // variables updated by ZM
  const auto& T_mid    = get_field_out("T_mid")      .get_view<Real**>();
  const auto& qv       = get_field_out("qv")         .get_view<Real**>();
  const auto& qc       = get_field_out("qc")         .get_view<Real**>();
  const auto& qi       = get_field_out("qi")         .get_view<Real**>();
  const auto& nc       = get_field_out("nc")         .get_view<Real**>();
  const auto& ni       = get_field_out("ni")         .get_view<Real**>();
  const auto& winds_f  = get_field_out("horiz_winds"); // (ncol, nwind, nlev)
  const auto  winds_v  = winds_f.get_view<Real***>();
  const auto& uwind    = winds_f.get_component(0).get_view<Real**>();
  const auto& vwind    = winds_f.get_component(1).get_view<Real**>();
  const auto& t_prev   = get_field_out("zm_t_prev")  .get_view<Real**>();
  const auto& q_prev   = get_field_out("zm_q_prev")  .get_view<Real**>();

  zm_input.T_mid = T_mid;
  zm_input.qv    = qv;
  zm_input.qc    = qc;
  zm_input.uwind = uwind;
  zm_input.vwind = vwind;

  zm_input.t_prev = t_prev;
  zm_input.q_prev = q_prev;

  if (is_first_step) {
    Kokkos::deep_copy(zm_input.t_prev, zm_input.T_mid);
    Kokkos::deep_copy(zm_input.q_prev, zm_input.qv);
  }

  const auto& precip_liq_surf_mass = get_field_out("precip_liq_surf_mass").get_view<Real*>();
  const auto& precip_ice_surf_mass = get_field_out("precip_ice_surf_mass").get_view<Real*>();

  zm_output.mcsp_ds_out = get_field_out("mcsp_ds_out").get_view<Real**>();
  zm_output.mcsp_dq_out = get_field_out("mcsp_dq_out").get_view<Real**>();
  zm_output.mcsp_du_out = get_field_out("mcsp_du_out").get_view<Real**>();
  zm_output.mcsp_dv_out = get_field_out("mcsp_dv_out").get_view<Real**>();
  zm_output.mcsp_freq   = get_field_out("mcsp_freq")  .get_view<Real*>();
  zm_output.mcsp_shear  = get_field_out("mcsp_shear") .get_view<Real*>();
  const auto mcsp_shear_mask = get_field_out("mcsp_shear").get_valid_mask().get_view<int*>();
  zm_output.zm_depth    = get_field_out("zm_depth")   .get_view<Real*>();

  zm_output.evap_ds_out = get_field_out("evap_ds_out").get_view<Real**>();
  zm_output.evap_dq_out = get_field_out("evap_dq_out").get_view<Real**>();

  zm_output.c0_sat_frac = get_field_out("zm_c0_sat_frac").get_view<Real*>();
  zm_output.c0_rh_fac   = get_field_out("zm_c0_rh_fac")  .get_view<Real*>();
  zm_output.c0_eff      = get_field_out("zm_c0_eff")     .get_view<Real**>();

  //----------------------------------------------------------------------------
  // initialize output buffer variables
  zm_output.init_all(m_ncol, nlev_mid);

  //----------------------------------------------------------------------------
  // create local temporaries of input variables to avoid "Implicit capture" warning
  const auto loc_zm_input_phis      = zm_input.phis;
  const auto loc_zm_input_z_mid     = zm_input.z_mid;
  const auto loc_zm_input_z_del     = zm_input.z_del;
  const auto loc_zm_input_z_int     = zm_input.z_int;
  const auto loc_zm_input_p_mid     = zm_input.p_mid;
  const auto loc_zm_input_p_int     = zm_input.p_int;
  const auto loc_zm_input_p_del     = zm_input.p_del;
  // Condensate water loading: R* uses the dry-air mass fraction q_dry (not used if disabled)
  const bool water_loading = m_params.get<bool>("water_loading", false);
  auto loc_q_dry = loc_zm_input_p_del;
  if (water_loading) {
    compute_q_dry(m_q_dry, m_params.get<std::vector<std::string>>("water_loading_condensates"),
                  [&](const std::string& n) { return get_field_in(n); });
    loc_q_dry = m_q_dry.get_view<const Real**>();
  }
  const auto loc_zm_input_T_mid     = zm_input.T_mid;
  const auto loc_zm_input_qv        = zm_input.qv;
  const auto loc_zm_input_cldfrac   = zm_input.cldfrac;
  const auto loc_zm_input_uwind     = zm_input.uwind;
  const auto loc_zm_input_vwind     = zm_input.vwind;
  const auto loc_zm_input_tmp_s_mid = zm_input.tmp_s_mid;
  const auto loc_zm_input_tmp_T_mid = zm_input.tmp_T_mid;
  const auto loc_zm_input_tmp_qv    = zm_input.tmp_qv;
  const auto loc_zm_input_tmp_winds = zm_input.tmp_winds;

  //----------------------------------------------------------------------------
  // create local temporaries of final output variables to avoid "Implicit capture" warning
  const auto loc_zm_output_prec             = zm_output.prec;
  const auto loc_zm_output_snow             = zm_output.snow;
  const auto loc_zm_output_cape             = zm_output.cape;
  const auto loc_zm_output_dcape            = zm_output.dcape;
  const auto loc_zm_output_msemax_klev      = zm_output.msemax_klev;
  const auto loc_zm_output_cldtop_klev      = zm_output.cldtop_klev;
  const auto loc_zm_output_activity         = zm_output.activity;
  const auto loc_zm_output_tend_out_t       = zm_output.tend_out_t;
  const auto loc_zm_output_tend_out_s       = zm_output.tend_out_s;
  const auto loc_zm_output_tend_out_qv      = zm_output.tend_out_qv;
  const auto loc_zm_output_tend_out_u       = zm_output.tend_out_u;
  const auto loc_zm_output_tend_out_v       = zm_output.tend_out_v;
  const auto loc_zm_output_tend_tmp_s       = zm_output.tend_tmp_s;
  const auto loc_zm_output_tend_tmp_qv      = zm_output.tend_tmp_qv;
  const auto loc_zm_output_tend_tmp_winds   = zm_output.tend_tmp_winds;

  const auto loc_zm_output_rain_prod        = zm_output.rain_prod;
  const auto loc_zm_output_tend_s_snwprd    = zm_output.tend_s_snwprd;
  const auto loc_zm_output_tend_s_snwevmlt  = zm_output.tend_s_snwevmlt;
  const auto loc_zm_output_ntprprd          = zm_output.ntprprd;
  const auto loc_zm_output_ntsnprd          = zm_output.ntsnprd;
  const auto loc_zm_output_flxprec          = zm_output.flxprec;
  const auto loc_zm_output_flxsnow          = zm_output.flxsnow;
  const auto loc_zm_output_mcsp_ds_out      = zm_output.mcsp_ds_out;
  const auto loc_zm_output_mcsp_dq_out      = zm_output.mcsp_dq_out;
  const auto loc_zm_output_mcsp_du_out      = zm_output.mcsp_du_out;
  const auto loc_zm_output_mcsp_dv_out      = zm_output.mcsp_dv_out;
  const auto loc_zm_output_mcsp_freq        = zm_output.mcsp_freq;
  const auto loc_zm_output_mcsp_shear       = zm_output.mcsp_shear;
  const auto loc_zm_output_shear_u          = zm_output.shear_u;
  const auto loc_zm_output_shear_v          = zm_output.shear_v;
  const auto loc_zm_output_zm_depth         = zm_output.zm_depth;

  const auto loc_zm_output_evap_ds_out      = zm_output.evap_ds_out;
  const auto loc_zm_output_evap_dq_out      = zm_output.evap_dq_out;

  const auto loc_zm_output_c0_sat_frac      = zm_output.c0_sat_frac;
  const auto loc_zm_output_c0_rh_fac        = zm_output.c0_rh_fac;
  const auto loc_zm_output_c0_eff           = zm_output.c0_eff;

  const auto loc_zm_output_mflx_up          = zm_output.mflx_up;
  const auto loc_zm_output_entr_up          = zm_output.entr_up;
  const auto loc_zm_output_detr_up          = zm_output.detr_up;
  const auto loc_zm_output_mflx_dn          = zm_output.mflx_dn;
  const auto loc_zm_output_entr_dn          = zm_output.entr_dn;
  const auto loc_zm_output_p_del_mb         = zm_output.p_del_mb;
  const auto loc_zm_output_dsubcld          = zm_output.dsubcld;
  const auto loc_zm_output_ql               = zm_output.ql;
  const auto loc_zm_output_rliq             = zm_output.rliq;
  const auto loc_zm_output_dlf              = zm_output.dlf;

  //----------------------------------------------------------------------------
  // calculate altitude on interfaces (z_int) and mid-points (z_mid)
  Kokkos::parallel_for(scan_policy, KOKKOS_LAMBDA (const KT::MemberType& team) {
    const int i = team.league_rank();
    const auto p_mid_i = ekat::subview(loc_zm_input_p_mid, i);
    const auto p_del_i = ekat::subview(loc_zm_input_p_del, i);
    const auto q_dry_i = ekat::subview(loc_q_dry, i);
    const auto T_mid_i = ekat::subview(loc_zm_input_T_mid, i);
    const auto qv_i    = ekat::subview(loc_zm_input_qv,    i);
    const auto z_mid_i = ekat::subview(loc_zm_input_z_mid, i);
    const auto z_del_i = ekat::subview(loc_zm_input_z_del, i);
    const auto z_int_i = ekat::subview(loc_zm_input_z_int, i);
    const auto z_surf = 0.0; // ZM expects z_mid & z_int to be altitude above the surface
    PF::calculate_dz(team, p_del_i, p_mid_i, T_mid_i, q_dry_i, qv_i, water_loading, z_del_i);
    team.team_barrier();
    PF::calculate_z_int(team, nlev_mid, z_del_i, z_surf, z_int_i);
    team.team_barrier();
    PF::calculate_z_mid(team, nlev_mid, z_int_i, z_mid_i);
    team.team_barrier();
  });

  //----------------------------------------------------------------------------
  // calculate temperature perturbation from SHOC thetal varance for ZM parcel/CAPE

  zm_input.calculate_tpert(m_ncol, nlev_mid, is_first_step);

  //----------------------------------------------------------------------------
  // run the ZM scheme

  // Allocate the Workspace for the MCSP / evap / momentum kernels below.
  // Slot length is nlev_int*nwind to fit zm_transport_momentum's (nwind, nlev_int) buffers.
  WSM wsm( nlev_int*nwind, 16, team_policy);

  //--------------------------------------------------------------------------
  // calculate the low-level shear prior to zm_conv_main() - this is used by
  // MCSP and by the optional shear scaling of evaporation in zm_conv_evap()

  const bool calc_shear = zm_opts.mcsp_enabled || zm_opts.use_shear_scaling_evap;

  if (calc_shear) {
    Kokkos::parallel_for(team_policy, KOKKOS_LAMBDA(const KT::MemberType& team) {
      const Int i = team.league_rank();
      const auto p_mid_i = ekat::subview(loc_zm_input_p_mid, i);
      const auto uwind_i = ekat::subview(loc_zm_input_uwind, i);
      const auto vwind_i = ekat::subview(loc_zm_input_vwind, i);
      Real shear_u_i = 0;
      Real shear_v_i = 0;
      ZMF::zm_conv_mcsp_calculate_shear(team, nlev_mid, p_mid_i, uwind_i, vwind_i, shear_u_i, shear_v_i);
      Kokkos::single(Kokkos::PerTeam(team), [&] () {
        loc_zm_output_shear_u(i)    = shear_u_i;
        loc_zm_output_shear_v(i)    = shear_v_i;
        loc_zm_output_mcsp_shear(i) = zm_opts.calc_shear_metric(shear_u_i, shear_v_i);
        mcsp_shear_mask(i) = (loc_zm_output_mcsp_shear(i) == constants::fill_value<Real>) ? 0 : 1;
      });
    });
  } else {
    // keep the shear buffers and output defined (and masked) when nothing uses them
    Kokkos::deep_copy(zm_output.shear_u, 0);
    Kokkos::deep_copy(zm_output.shear_v, 0);
    Kokkos::deep_copy(zm_output.mcsp_shear, constants::fill_value<Real>);
    Kokkos::deep_copy(mcsp_shear_mask, 0);
  }

  //--------------------------------------------------------------------------
  // calculate the column saturation fraction and the autoconversion (c0)
  // scaling factors prior to zm_conv_main(). The saturation fraction is
  // SF = sum(qv*dp) / sum(qsat*dp) over the layer c0_sf_p_top <= p_mid <= c0_sf_p_bot,
  // using the same qsat formula as ZM. The c0 humidity factor is passed to
  // zm_conv_main() and is exactly one when use_rh_scaling_c0=false. The
  // effective c0 profile is a diagnostic only; ZM recomputes the same values
  // internally where the updraft is active.
  {
    const auto loc_landfrac = zm_input.landfrac;
    Kokkos::parallel_for(team_policy, KOKKOS_LAMBDA(const KT::MemberType& team) {
      const Int i = team.league_rank();
      Real q_sum = 0;
      Real qsat_sum = 0;
      Kokkos::parallel_reduce(Kokkos::TeamVectorRange(team, nlev_mid), [&] (const Int& k, Real& val) {
        const Real p_k = loc_zm_input_p_mid(i,k);
        if (p_k >= zm_opts.c0_sf_p_top && p_k <= zm_opts.c0_sf_p_bot) {
          val += loc_zm_input_qv(i,k) * loc_zm_input_p_del(i,k);
        }
      }, q_sum);
      Kokkos::parallel_reduce(Kokkos::TeamVectorRange(team, nlev_mid), [&] (const Int& k, Real& val) {
        const Real p_k = loc_zm_input_p_mid(i,k);
        if (p_k >= zm_opts.c0_sf_p_top && p_k <= zm_opts.c0_sf_p_bot) {
          Real es_k, qs_k;
          ZMF::qsat_hPa(loc_zm_input_T_mid(i,k), p_k*ZMF::ZMC::pa_to_mb, es_k, qs_k);
          val += qs_k * loc_zm_input_p_del(i,k);
        }
      }, qsat_sum);
      team.team_barrier();
      // if the layer is empty (surface above c0_sf_p_top) report saturation and
      // apply no humidity scaling. The factor is set to one directly rather than
      // passed through the ramp, since c0_sf_hi > 1 would otherwise still reduce c0
      const bool sf_layer_empty = !(qsat_sum > 0);
      const Real sat_frac  = sf_layer_empty ? Real(1) : q_sum / qsat_sum;
      const Real c0_rh_fac = sf_layer_empty ? Real(1) : zm_opts.calc_c0_rh_factor(sat_frac);
      const Real c0_base   = zm_opts.calc_c0_base(loc_landfrac(i));
      Kokkos::single(Kokkos::PerTeam(team), [&] () {
        loc_zm_output_c0_sat_frac(i) = sat_frac;
        loc_zm_output_c0_rh_fac(i)   = c0_rh_fac;
      });
      Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev_mid), [&] (const Int& k) {
        loc_zm_output_c0_eff(i,k) = zm_opts.calc_c0(c0_base, c0_rh_fac, loc_zm_input_T_mid(i,k));
      });
    });
  }

  //--------------------------------------------------------------------------
  // run the main ZM scheme
  start_timer("EAMxx::zm::main");
  ZMF::zm_conv_main(zm_opts, m_ncol, nlev_mid, nlev_int, is_first_step, dt,
                    zm_input.T_mid, zm_input.qv, zm_input.omega,
                    zm_input.p_mid, zm_input.p_int, zm_input.p_del,
                    zm_input.phis, zm_input.z_mid, zm_input.z_int,
                    zm_input.pblh, zm_input.tpert, zm_input.landfrac,
                    zm_output.c0_rh_fac,
                    zm_input.t_prev, zm_input.q_prev,
                    zm_output.msemax_klev, zm_output.cldtop_klev,
                    zm_output.activity,
                    zm_output.prec, zm_output.tend_out_s, zm_output.tend_out_qv,
                    zm_output.cape, zm_output.dcape,
                    zm_output.mass_flux, zm_output.prec_flux,
                    zm_output.zdu,
                    zm_output.mflx_up, zm_output.entr_up, zm_output.detr_up,
                    zm_output.mflx_dn, zm_output.entr_dn,
                    zm_output.p_del_mb, zm_output.dsubcld,
                    zm_output.ql, zm_output.rliq, zm_output.rain_prod, zm_output.dlf,
                    zm_output.ktm, zm_output.kbm );
  stop_timer("EAMxx::zm::main");

  //--------------------------------------------------------------------------
  // MCSP modifies tendencies from zm_conv_main() prior to updating the state

  if (zm_opts.mcsp_enabled) {

    // initialize intermediate output tendencies for MCSP
    zm_output.init_tmp(m_ncol, nlev_mid);

    // perform the MCSP calculations
    Kokkos::parallel_for(team_policy, KOKKOS_LAMBDA(const KT::MemberType& team) {
      const Int i = team.league_rank();
      const auto phis_i         = loc_zm_input_phis(i);
      const auto cldtop_klev_i  = loc_zm_output_cldtop_klev(i);
      const auto z_mid_i        = ekat::subview(loc_zm_input_z_mid, i);
      const auto p_mid_i        = ekat::subview(loc_zm_input_p_mid, i);
      const auto p_int_i        = ekat::subview(loc_zm_input_p_int, i);
      const auto p_del_i        = ekat::subview(loc_zm_input_p_del, i);
      const auto T_mid_i        = ekat::subview(loc_zm_input_T_mid, i);
      const auto qv_i           = ekat::subview(loc_zm_input_qv, i);
      const auto uwind_i        = ekat::subview(loc_zm_input_uwind, i);
      const auto vwind_i        = ekat::subview(loc_zm_input_vwind, i);
      const auto tmp_s_mid_i    = ekat::subview(loc_zm_input_tmp_s_mid, i);
      const auto tend_out_s_i   = ekat::subview(loc_zm_output_tend_out_s, i);
      const auto tend_out_qv_i  = ekat::subview(loc_zm_output_tend_out_qv, i);
      const auto tend_out_u_i   = ekat::subview(loc_zm_output_tend_out_u, i);
      const auto tend_out_v_i   = ekat::subview(loc_zm_output_tend_out_v, i);
      const auto tend_tmp_s_i   = ekat::subview(loc_zm_output_tend_tmp_s, i);
      const auto tend_tmp_qv_i  = ekat::subview(loc_zm_output_tend_tmp_qv, i);
      const auto tend_tmp_winds_i = ekat::subview(loc_zm_output_tend_tmp_winds, i); // (nwind, nlev)
      const auto tend_tmp_u_i   = ekat::subview(tend_tmp_winds_i, 0);               // (nlev)
      const auto tend_tmp_v_i   = ekat::subview(tend_tmp_winds_i, 1);               // (nlev)
      const auto mcsp_ds_out_i  = ekat::subview(loc_zm_output_mcsp_ds_out, i);
      const auto mcsp_dq_out_i  = ekat::subview(loc_zm_output_mcsp_dq_out, i);
      const auto mcsp_du_out_i  = ekat::subview(loc_zm_output_mcsp_du_out, i);
      const auto mcsp_dv_out_i  = ekat::subview(loc_zm_output_mcsp_dv_out, i);
      auto& mcsp_freq_i         = loc_zm_output_mcsp_freq(i);
      auto& mcsp_shear_i        = loc_zm_output_mcsp_shear(i);
      const Real shear_u_i      = loc_zm_output_shear_u(i);
      const Real shear_v_i      = loc_zm_output_shear_v(i);
      auto& zm_depth_i          = loc_zm_output_zm_depth(i);

      // calculate DSE for MCSP
      Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev_mid), [&] (const int k) {
        tmp_s_mid_i(k) = T_mid_i(k)*PC::CP.value + z_mid_i(k)*PC::gravit.value + phis_i;
      });
      team.team_barrier();

      // call the MCSP scheme
      ZMF::zm_conv_mcsp_tend( team, wsm.get_workspace(team), zm_opts, nlev_mid, nlev_int, dt,
        cldtop_klev_i, p_mid_i, p_int_i, p_del_i, tmp_s_mid_i, qv_i, uwind_i, vwind_i,
        shear_u_i, shear_v_i,
        tend_out_s_i, tend_out_qv_i,
        tend_tmp_s_i, tend_tmp_qv_i, tend_tmp_u_i, tend_tmp_v_i,
        mcsp_ds_out_i, mcsp_dq_out_i, mcsp_du_out_i, mcsp_dv_out_i,
        mcsp_freq_i, mcsp_shear_i, zm_depth_i );

      // add MCSP tendencies to output tendencies
      Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev_mid), [&] (const int k) {
        tend_out_s_i(k)  += tend_tmp_s_i(k);
        tend_out_qv_i(k) += tend_tmp_qv_i(k);
        tend_out_u_i(k)  += tend_tmp_u_i(k);
        tend_out_v_i(k)  += tend_tmp_v_i(k);
      });
    });

  }

  //--------------------------------------------------------------------------
  // apply tendencies from zm_conv_main() (& MCSP) to temporary state variables for zm_conv_evap()

  Kokkos::parallel_for(KT::RangePolicy(0, m_ncol*nlev_mid), KOKKOS_LAMBDA (const int idx) {
    const int i = idx/nlev_mid;
    const int k = idx%nlev_mid;
    // calculate temporary T/qv for zm_conv_evap()
    loc_zm_input_tmp_T_mid(i,k) = loc_zm_input_T_mid(i,k) + loc_zm_output_tend_out_s(i,k)/PC::CP.value * dt;
    loc_zm_input_tmp_qv(i,k)    = loc_zm_input_qv(i,k)    + loc_zm_output_tend_out_qv(i,k) * dt;
    // calculate temporary winds for zm_transport_momentum()
    loc_zm_input_tmp_winds(i,0,k) = loc_zm_input_uwind(i,k) + loc_zm_output_tend_out_u(i,k) * dt;
    loc_zm_input_tmp_winds(i,1,k) = loc_zm_input_vwind(i,k) + loc_zm_output_tend_out_v(i,k) * dt;
  });

  //--------------------------------------------------------------------------
  // Compute the precipitation, rain evaporation, and snow formation/melting
  // Note - this routine expects an updated state following zm_conv_main() (+MCSP)

  // initialize intermediate output tendencies for zm_conv_evap()
  zm_output.init_tmp(m_ncol, nlev_mid);

  // Zero evap_ds/dq_out for all columns before zm_conv_evap.
  zm_output.init_out(m_ncol, nlev_mid);

  // perform the convective evaporation calculations
  Kokkos::parallel_for(team_policy, KOKKOS_LAMBDA(const KT::MemberType& team) {
    const Int i = team.league_rank();
    // skip inactive columns: zm_conv_main leaves p_del_mb (=dp) zero for them,
    // and zm_transport_momentum divides by dp, which would produce NaNs
    if (!loc_zm_output_activity(i)) return;
    const auto p_mid_i            = ekat::subview(loc_zm_input_p_mid, i);
    const auto p_del_i            = ekat::subview(loc_zm_input_p_del, i);
    const auto T_mid_i            = ekat::subview(loc_zm_input_T_mid, i);
    const auto qv_i               = ekat::subview(loc_zm_input_qv, i);
    const auto tmp_T_mid_i        = ekat::subview(loc_zm_input_tmp_T_mid, i);
    const auto tmp_qv_i           = ekat::subview(loc_zm_input_tmp_qv, i);
    const auto rain_prod_i        = ekat::subview(loc_zm_output_rain_prod, i);
    const auto cldfrac_i          = ekat::subview(loc_zm_input_cldfrac, i);
    const auto tend_out_s_i       = ekat::subview(loc_zm_output_tend_out_s, i);
    const auto tend_out_qv_i      = ekat::subview(loc_zm_output_tend_out_qv, i);
    const auto tend_tmp_s_i       = ekat::subview(loc_zm_output_tend_tmp_s, i);
    const auto tend_tmp_qv_i      = ekat::subview(loc_zm_output_tend_tmp_qv, i);
    const auto tend_s_snwprd_i    = ekat::subview(loc_zm_output_tend_s_snwprd, i);
    const auto tend_s_snwevmlt_i  = ekat::subview(loc_zm_output_tend_s_snwevmlt, i);
    const auto ntprprd_i          = ekat::subview(loc_zm_output_ntprprd, i);
    const auto ntsnprd_i          = ekat::subview(loc_zm_output_ntsnprd, i);
    const auto flxprec_i          = ekat::subview(loc_zm_output_flxprec, i);
    const auto flxsnow_i          = ekat::subview(loc_zm_output_flxsnow, i);
    const auto evap_ds_out_i      = ekat::subview(loc_zm_output_evap_ds_out, i);
    const auto evap_dq_out_i      = ekat::subview(loc_zm_output_evap_dq_out, i);

    // evaporation efficiency, optionally scaled by the low-level shear
    const Real evap_efficiency_i = calc_shear ? zm_opts.calc_evap_efficiency(loc_zm_output_mcsp_shear(i))
                                              : zm_opts.evap_efficiency_max;

    // call the ZM evap scheme
    ZMF::zm_conv_evap( team, zm_opts, nlev_mid, nlev_int, dt, evap_efficiency_i,
      p_mid_i, p_del_i, tmp_T_mid_i, tmp_qv_i, rain_prod_i, cldfrac_i,
      tend_tmp_s_i, tend_tmp_qv_i, tend_s_snwprd_i, tend_s_snwevmlt_i,
      loc_zm_output_prec(i), loc_zm_output_snow(i),
      ntprprd_i, ntsnprd_i, flxprec_i, flxsnow_i );

    // add zm_conv_evap() tendencies to output tendencies and update temporary state variables
    Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev_mid), [&] (const int k) {
      tend_out_s_i(k)  += tend_tmp_s_i(k);
      tend_out_qv_i(k) += tend_tmp_qv_i(k);
      evap_ds_out_i(k) = tend_tmp_s_i(k);
      evap_dq_out_i(k) = tend_tmp_qv_i(k);
    });

  });

  //--------------------------------------------------------------------------
  // convective momentum transport

  // initialize intermediate output tendencies for zm_transport_momentum()
  zm_output.init_tmp(m_ncol, nlev_mid);

  // domain-wide convection level bounds from zm_conv_main (host scalars captured by value)
  const Int ktm = zm_output.ktm;
  const Int kbm = zm_output.kbm;

  Kokkos::parallel_for(team_policy, KOKKOS_LAMBDA(const KT::MemberType& team) {
    const Int i = team.league_rank();
    // skip inactive columns: zm_conv_main leaves p_del_mb (=dp) zero for them,
    // and zm_transport_momentum divides by dp, which would produce NaNs
    if (!loc_zm_output_activity(i)) return;
    // MCSP-updated winds in (nwind, nlev) == (m,k) layout for wind_mid
    const auto wind_mid_i     = ekat::subview(loc_zm_input_tmp_winds, i);
    const auto mflx_up_i      = ekat::subview(loc_zm_output_mflx_up, i);
    const auto mflx_dn_i      = ekat::subview(loc_zm_output_mflx_dn, i);
    const auto detr_up_i      = ekat::subview(loc_zm_output_detr_up, i);
    const auto entr_up_i      = ekat::subview(loc_zm_output_entr_up, i);
    const auto entr_dn_i      = ekat::subview(loc_zm_output_entr_dn, i);
    const auto p_del_mb_i     = ekat::subview(loc_zm_output_p_del_mb, i);

    const auto tend_out_s_i   = ekat::subview(loc_zm_output_tend_out_s, i);
    const auto tend_out_u_i   = ekat::subview(loc_zm_output_tend_out_u, i);
    const auto tend_out_v_i   = ekat::subview(loc_zm_output_tend_out_v, i);

    // seten output buffer, and combined (nwind, nlev) momentum tendency output
    const auto tend_tmp_s_i   = ekat::subview(loc_zm_output_tend_tmp_s, i);
    const auto wind_tend_i    = ekat::subview(loc_zm_output_tend_tmp_winds, i);

    // call the ZM momentum transport scheme
    ZMF::zm_transport_momentum( team, wsm.get_workspace(team), nlev_mid, nlev_int, dt,
      wind_mid_i, 2,
      mflx_up_i, mflx_dn_i, detr_up_i, entr_up_i, entr_dn_i, p_del_mb_i,
      loc_zm_output_cldtop_klev(i), loc_zm_output_msemax_klev(i), ktm, kbm,
      wind_tend_i,    // momentum tendency (nwind, nlev)
      tend_tmp_s_i ); // seten (KE-dissipation dry static energy tendency)

    // add zm_transport_momentum tendencies to output tendencies
    // (mirrors EAM: output_tend_{u,v} += tx_wind_tend; output_tend_s += seten)
    Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev_mid), [&] (const int k) {
      tend_out_s_i(k)  += tend_tmp_s_i(k);
      tend_out_u_i(k)  += wind_tend_i(0,k);
      tend_out_v_i(k)  += wind_tend_i(1,k);
    });

  });

  //----------------------------------------------------------------------------
  // update prognostic fields

  // accumulate surface precipitation fluxes
  Kokkos::parallel_for("zm_update_precip",
    KT::RangePolicy(0, m_ncol), KOKKOS_LAMBDA (const int i) {
    static constexpr Real zero = 0.0;
    auto prec_liq = loc_zm_output_prec(i) - loc_zm_output_snow(i);
    precip_liq_surf_mass(i) += Kokkos::max(zero,prec_liq) * PC::RHO_H2O.value * dt;
    precip_ice_surf_mass(i) += loc_zm_output_snow(i) * PC::RHO_H2O.value * dt;
  });

  // update 3D prognostic variables
  const auto& zm_detr_qc = get_field_out("zm_detr_qc").get_view<Real**>();
  const auto& zm_detr_qi = get_field_out("zm_detr_qi").get_view<Real**>();
  const auto& zm_detr_nc = get_field_out("zm_detr_nc").get_view<Real**>();
  const auto& zm_detr_ni = get_field_out("zm_detr_ni").get_view<Real**>();
  const auto& deep_conv_t_tend  = get_field_out("deep_conv_t_tend") .get_view<Real**>();
  Kokkos::parallel_for("zm_update_prognostic",
    KT::RangePolicy(0, m_ncol*nlev_mid), KOKKOS_LAMBDA (const int idx) {
    const int i = idx/nlev_mid;
    const int k = idx%nlev_mid;
    static constexpr Real zero  = 0.0;
    static constexpr Real three = 3.0;
    static constexpr Real four  = 4.0;
    // partition detrained cloud water (dlf) into liquid and ice by temperature
    // (this method is equivalent to how ZM dlf was applied in CLUBB for EAMv2)
    Real ice_frac;
    if      (T_mid(i,k) > ZMF::ZMC::dlf_tk1) ice_frac = 0;
    else if (T_mid(i,k) < ZMF::ZMC::dlf_tk2) ice_frac = 1;
    else               ice_frac = (ZMF::ZMC::dlf_tk1 - T_mid(i,k))
                                 /(ZMF::ZMC::dlf_tk1 - ZMF::ZMC::dlf_tk2);
    // liq/ice mass detrainment tendencies
    zm_detr_qc(i,k) = (1 - ice_frac) * Kokkos::max(loc_zm_output_dlf(i,k), zero);
    zm_detr_qi(i,k) = ice_frac       * Kokkos::max(loc_zm_output_dlf(i,k), zero);
    // liq/ice number detrainment tendencies
    zm_detr_nc(i,k) = zm_detr_qc(i,k) / ( four/three*PC::Pi
                                          * Kokkos::pow(ZMF::ZMC::cld_liq_radius,three)
                                          * ZMF::ZMC::cld_liq_density);
    zm_detr_ni(i,k) = zm_detr_qi(i,k) / ( four/three*PC::Pi
                                          * Kokkos::pow(ZMF::ZMC::cld_ice_radius,three)
                                          * ZMF::ZMC::cld_ice_density);
    // convert dry static energy tendency to temperature tendency
    loc_zm_output_tend_out_t(i,k) = loc_zm_output_tend_out_s(i,k)/PC::CP.value;

    // apply tendencies (winds via the combined (ncol,nwind,nlev) field view)
    T_mid(i,k)     += loc_zm_output_tend_out_t (i,k) * dt;
    qv   (i,k)     += loc_zm_output_tend_out_qv(i,k) * dt;
    if (zm_opts.apply_detr_tend) {
      qc (i,k)     += zm_detr_qc(i,k) * dt;
      qi (i,k)     += zm_detr_qi(i,k) * dt;
      nc (i,k)     += zm_detr_nc(i,k) * dt;
      ni (i,k)     += zm_detr_ni(i,k) * dt;
      // latent heat of fusion released when detrained condensate, which is
      // liquid-only in ZM without zm_microp, is partitioned into ice
      // (mirrors EAM: ptend%s = dlf * ice_frac * latice in clubb_intr.F90)
      T_mid(i,k)   += zm_detr_qi(i,k) * PC::LatIce.value / PC::CP.value * dt;
    }
    winds_v(i,0,k) += loc_zm_output_tend_out_u (i,k) * dt;
    winds_v(i,1,k) += loc_zm_output_tend_out_v (i,k) * dt;
    // update "previous" T/qv variabiables for DCAPE
    t_prev(i,k) = T_mid(i,k);
    q_prev(i,k) = qv   (i,k);
    // save temperature tend for convective GWD
    deep_conv_t_tend(i,k) = loc_zm_output_tend_out_t(i,k);
  });

  //----------------------------------------------------------------------------
  // Update output fields

  // 2D diagnostic output (no vertical dimension)
  const auto& zm_prec        = get_field_out("zm_prec")    .get_view<Real*>();
  const auto& zm_snow        = get_field_out("zm_snow")    .get_view<Real*>();
  const auto& zm_cape        = get_field_out("zm_cape")    .get_view<Real*>();
  const auto& zm_dcape       = get_field_out("zm_dcape")   .get_view<Real*>();
  const auto& zm_activity    = get_field_out("zm_activity").get_view<Real*>();
  const auto& zm_cldtop_klev = get_field_out("zm_cldtop_klev")   .get_view<Real*>();
  const auto& zm_msemax_klev = get_field_out("zm_msemax_klev")   .get_view<Real*>();
  Kokkos::parallel_for("zm_diag_outputs_2D",m_ncol, KOKKOS_LAMBDA (const int i) {
    zm_prec       (i) = loc_zm_output_prec    (i);
    zm_snow       (i) = loc_zm_output_snow    (i);
    zm_cape       (i) = loc_zm_output_cape    (i);
    zm_dcape      (i) = loc_zm_output_dcape   (i);
    zm_activity   (i) = loc_zm_output_activity(i);
    zm_cldtop_klev(i) = loc_zm_output_cldtop_klev(i);
    zm_msemax_klev(i) = loc_zm_output_msemax_klev(i);
 });

  // 3D mid-level output
  // zm_conv_main returns the mass fluxes in [mb/s]; convert to [kg/m2/s] to
  // match the declared field units (mirrors EAM zm_conv_intr: mu/md * 100/g).
  // The entrainment/detrainment rates are already in [1/s] and are not scaled.
  // Note: the internal zm_output.mflx_up/mflx_dn stay in [mb/s] because
  // zm_transport_momentum consumes them together with p_del_mb [mb].
  constexpr Real mb_to_kgm2s = ZMF::ZMC::mb_to_pa / PC::gravit.value; // = 100/g
  const auto& mflx_up = get_field_out("zm_mflx_up").get_view<Real**>();
  const auto& entr_up = get_field_out("zm_entr_up").get_view<Real**>();
  const auto& detr_up = get_field_out("zm_detr_up").get_view<Real**>();
  const auto& mflx_dn = get_field_out("zm_mflx_dn").get_view<Real**>();
  const auto& entr_dn = get_field_out("zm_entr_dn").get_view<Real**>();
  Kokkos::parallel_for("zm_diag_outputs_3D_mid",
    KT::RangePolicy(0, m_ncol*nlev_mid), KOKKOS_LAMBDA (const int idx) {
    const int i = idx/nlev_mid;
    const int k = idx%nlev_mid;
    mflx_up(i,k) = loc_zm_output_mflx_up(i,k) * mb_to_kgm2s;
    entr_up(i,k) = loc_zm_output_entr_up(i,k);
    detr_up(i,k) = loc_zm_output_detr_up(i,k);
    mflx_dn(i,k) = loc_zm_output_mflx_dn(i,k) * mb_to_kgm2s;
    entr_dn(i,k) = loc_zm_output_entr_dn(i,k);
  });

  // 3D mid-level output for MAM wetscav coupling
  const auto& zm_rain_prod_out  = get_field_out("zm_rain_prod").get_view<Real**>();
  const auto& zm_icw_liq        = get_field_out("zm_icw_liq").get_view<Real**>();
  Kokkos::parallel_for("zm_aerosol_coupling_outputs",
    KT::RangePolicy(0, m_ncol*nlev_mid), KOKKOS_LAMBDA (const int idx) {
    const int i = idx/nlev_mid;
    const int k = idx%nlev_mid;
    // rain production rate (rprddp in EAM Fortran)
    zm_rain_prod_out(i,k) = loc_zm_output_rain_prod(i,k);
    // in-cloud liquid water mixing ratio (icwmrdp in EAM Fortran)
    zm_icw_liq(i,k)        = loc_zm_output_ql(i,k);
  });

  // 3D interface output
  // zm_conv_main returns the convective mass flux in [mb/s]; convert to
  // [kg/m2/s] to match the declared field units (mirrors EAM zm_conv_intr:
  // mcon * 100/g).
  const auto loc_zm_output_mass_flux = zm_output.mass_flux;
  const auto& mass_flux_int = get_field_out("zm_mass_flux_int").get_view<Real**>();
  Kokkos::parallel_for("zm_diag_outputs_3D_int",
    KT::RangePolicy(0, m_ncol*nlev_int), KOKKOS_LAMBDA (const int idx) {
    const int i = idx/nlev_int;
    const int k = idx%nlev_int;
    mass_flux_int(i,k) = loc_zm_output_mass_flux(i,k) * mb_to_kgm2s;
  });

} // ZMDeepConvection::run_impl

/*------------------------------------------------------------------------------------------------*/
void ZMDeepConvection::finalize_impl ()
{
  ZMF::zm_finalize();
}

/*------------------------------------------------------------------------------------------------*/
namespace {
// Round a byte count up to the alignment required by the Real/Scalar views carved from the buffer
using ZMScalar = typename zm::Functions<Real, DefaultDevice>::Scalar;
static_assert(sizeof(ZMScalar) == sizeof(Real),
              "ZM buffer layout assumes Scalar and Real have the same size");
constexpr size_t pad_to_buffer_alignment (const size_t nbytes)
{
  constexpr size_t align = alignof(Real) > alignof(ZMScalar) ? alignof(Real) : alignof(ZMScalar);
  return ((nbytes + align - 1) / align) * align;
}
} // anonymous namespace

/*------------------------------------------------------------------------------------------------*/
size_t ZMDeepConvection::requested_buffer_size_in_bytes() const
{
  const int nlev_mid = m_nlev;
  const int nlev_int = m_nlev+1;
  size_t zm_buffer_size = 0;

  zm_buffer_size+= ZMF::ZmInputState::num_1d_scalr * sizeof(Scalar)* m_ncol;
  zm_buffer_size+= ZMF::ZmInputState::num_2d_midlv * sizeof(Real)  * m_ncol * nlev_mid;
  zm_buffer_size+= ZMF::ZmInputState::num_2d_intfc * sizeof(Real)  * m_ncol * nlev_int;
  zm_buffer_size+= ZMF::ZmInputState::num_3d_midlv * sizeof(Real)  * m_ncol * nwind * nlev_mid;

  zm_buffer_size+= ZMF::ZmOutputTend::num_1d_scalr * sizeof(Scalar)* m_ncol;
  zm_buffer_size+= ZMF::ZmOutputTend::num_2d_midlv * sizeof(Real)  * m_ncol * nlev_mid;
  zm_buffer_size+= ZMF::ZmOutputTend::num_2d_intfc * sizeof(Real)  * m_ncol * nlev_int;
  zm_buffer_size+= ZMF::ZmOutputTend::num_3d_midlv * sizeof(Real)  * m_ncol * nwind * nlev_mid;

  const size_t num_1d_intgr = ZMF::ZmInputState::num_1d_intgr + ZMF::ZmOutputTend::num_1d_intgr;
  zm_buffer_size+= pad_to_buffer_alignment(num_1d_intgr * sizeof(Int) * m_ncol);

  return zm_buffer_size;
}

/*------------------------------------------------------------------------------------------------*/

void ZMDeepConvection::init_buffers(const ATMBufferManager &buffer_manager)
{
  auto buffer_chk = ( buffer_manager.allocated_bytes() >= requested_buffer_size_in_bytes() );
  EKAT_REQUIRE_MSG(buffer_chk,"Error! Buffers size not sufficient.\n");

  const int nlev_mid = m_nlev;
  const int nlev_int = m_nlev+1;

  constexpr auto num_1d_intgr = ZMF::ZmInputState::num_1d_intgr + ZMF::ZmOutputTend::num_1d_intgr;
  constexpr auto num_1d_scalr = ZMF::ZmInputState::num_1d_scalr + ZMF::ZmOutputTend::num_1d_scalr;
  constexpr auto num_2d_midlv = ZMF::ZmInputState::num_2d_midlv + ZMF::ZmOutputTend::num_2d_midlv;
  constexpr auto num_2d_intfc = ZMF::ZmInputState::num_2d_intfc + ZMF::ZmOutputTend::num_2d_intfc;

  //----------------------------------------------------------------------------
  Real* r_mem = buffer_manager.get_memory();

  //----------------------------------------------------------------------------
  // device 1D scalar scalars
  Scalar* scl_mem = reinterpret_cast<Scalar*>(r_mem);
  ZMF::uview_1d<Scalar>* ptrs_1d_scalr[num_1d_scalr]          = { &zm_input.tpert,
                                                                  &zm_output.prec,
                                                                  &zm_output.snow,
                                                                  &zm_output.cape,
                                                                  &zm_output.dcape,
                                                                  &zm_output.dsubcld,
                                                                  &zm_output.rliq,
                                                                  &zm_output.shear_u,
                                                                  &zm_output.shear_v,
                                                                };
  for (auto& v : ptrs_1d_scalr) {
    *v = ZMF::uview_1d<Scalar>(scl_mem, m_ncol);
    scl_mem += v->size();
  }

  r_mem = reinterpret_cast<Real*>(scl_mem);

  //----------------------------------------------------------------------------
  // device 2D views on mid-point levels
  ZMF::uview_2d<Real>* ptrs_2d_midlv[num_2d_midlv]            = { &zm_input.z_mid,
                                                                  &zm_input.z_del,
                                                                  &zm_input.tmp_s_mid,
                                                                  &zm_input.tmp_T_mid,
                                                                  &zm_input.tmp_qv,
                                                                  &zm_output.tend_out_t,
                                                                  &zm_output.tend_out_s,
                                                                  &zm_output.tend_out_qv,
                                                                  &zm_output.tend_out_u,
                                                                  &zm_output.tend_out_v,
                                                                  &zm_output.tend_tmp_s,
                                                                  &zm_output.tend_tmp_qv,
                                                                  &zm_output.tend_s_snwprd,
                                                                  &zm_output.tend_s_snwevmlt,
                                                                  &zm_output.rain_prod,
                                                                  &zm_output.snow_prod,
                                                                  &zm_output.ntprprd,
                                                                  &zm_output.ntsnprd,
                                                                  &zm_output.zdu,
                                                                  &zm_output.mflx_up,
                                                                  &zm_output.entr_up,
                                                                  &zm_output.detr_up,
                                                                  &zm_output.mflx_dn,
                                                                  &zm_output.entr_dn,
                                                                  &zm_output.p_del_mb,
                                                                  &zm_output.ql,
                                                                  &zm_output.dlf,
                                                                };
  for (auto& v : ptrs_2d_midlv) {
    *v = ZMF::uview_2d<Real>(r_mem, m_ncol, nlev_mid);
    r_mem += v->size();
  }
  //----------------------------------------------------------------------------
  // device 3D views on mid-point levels (ncol, nwind, nlev)
  zm_input.tmp_winds = ZMF::uview_3d<Real>(r_mem, m_ncol, nwind, nlev_mid);
  r_mem += zm_input.tmp_winds.size();
  zm_output.tend_tmp_winds = ZMF::uview_3d<Real>(r_mem, m_ncol, nwind, nlev_mid);
  r_mem += zm_output.tend_tmp_winds.size();
  //----------------------------------------------------------------------------
  // device 2D views on interface levels
  ZMF::uview_2d<Real>* ptrs_2d_intfc[num_2d_intfc]            = { &zm_input.z_int,
                                                                  &zm_output.prec_flux,
                                                                  &zm_output.snow_flux,
                                                                  &zm_output.mass_flux,
                                                                  &zm_output.flxprec,
                                                                  &zm_output.flxsnow,
                                                                };
  for (auto& v : ptrs_2d_intfc) {
    *v = ZMF::uview_2d<Real>(r_mem, m_ncol, nlev_int);
    r_mem += v->size();
  }
  //----------------------------------------------------------------------------
  // device 1D integer variables
  Int* i_mem = reinterpret_cast<Int*>(r_mem);
  ZMF::uview_1d<Int>* ptrs_1d_intgr[num_1d_intgr]             = { &zm_output.activity,
                                                                  &zm_output.msemax_klev,
                                                                  &zm_output.cldtop_klev,
                                                                };
  for (auto& v : ptrs_1d_intgr) {
    *v = ZMF::uview_1d<Int>(i_mem, m_ncol);
    i_mem += v->size();
  }
  //----------------------------------------------------------------------------
  const size_t real_bytes = (r_mem - buffer_manager.get_memory()) * sizeof(Real);
  // Measure the integer block from the pointer so the check validates the actual carving
  const size_t int_bytes  = (i_mem - reinterpret_cast<Int*>(r_mem)) * sizeof(Int);
  size_t used_mem = real_bytes + pad_to_buffer_alignment(int_bytes);
  auto mem_chk = ( used_mem == requested_buffer_size_in_bytes() );
  EKAT_REQUIRE_MSG(mem_chk,"Error! Used memory != requested memory for ZMDeepConvection.");
  //----------------------------------------------------------------------------
}

/*------------------------------------------------------------------------------------------------*/


} // namespace scream
