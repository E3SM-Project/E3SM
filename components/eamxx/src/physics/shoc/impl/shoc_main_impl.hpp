#ifndef SHOC_MAIN_IMPL_HPP
#define SHOC_MAIN_IMPL_HPP

#include "shoc_functions.hpp" // for ETI only but harmless for GPU

#include <ekat_team_policy_utils.hpp>
#include <ekat_subview_utils.hpp>

#include <iomanip>

namespace scream {
namespace shoc {

/*
 * Implementation of shoc shoc_main. Clients should NOT
 * #include this file, but include shoc_functions.hpp instead.
 */

template<typename S, typename D>
Int Functions<S,D>::shoc_init(
  const Int&                  nbot_shoc,
  const Int&                  ntop_shoc,
  const view_1d<const Pack>& pref_mid)
{
  using ExeSpace = typename KT::ExeSpace;
  using TPF      = ekat::TeamPolicyFactory<ExeSpace>;

  // This function calculates the maximum number of levels
  // in pbl from surface

  view_1d<Int> npbl_d("npbl",1);

  const auto policy = TPF::get_default_team_policy(1, 1);
  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {

    const Scalar pblmaxp = SC::pblmaxp;

    Int npbl_val = 1;

    const int begin_pack_indx = ntop_shoc/Pack::n;
    const int end_pack_indx   = nbot_shoc/Pack::n+1;
    Kokkos::parallel_reduce(Kokkos::TeamVectorRange(team, begin_pack_indx, end_pack_indx),
                                                    [&] (const Int& k, Int& local_max) {
      auto range = ekat::range<IntPack>(k*Pack::n);
      auto condition = (range >= ntop_shoc && range < nbot_shoc);
      if (condition.any()) {
        condition = condition && pref_mid(k) >= pblmaxp;
      }

      auto levels_from_surface = nbot_shoc - range;
      levels_from_surface.set(!condition, 1);

      if (local_max < ekat::max(levels_from_surface))
        local_max = ekat::max(levels_from_surface);

    }, Kokkos::Max<Int>(npbl_val));

    npbl_d(0) = npbl_val;
  });

  const auto host_view = Kokkos::create_mirror_view(npbl_d);
  Kokkos::deep_copy(host_view, npbl_d);

  return host_view(0);
}

#ifndef SCREAM_SHOC_SMALL_KERNELS
template<typename S, typename D>
KOKKOS_FUNCTION
void Functions<S,D>::shoc_main_internal(
  const MemberType&            team,
  const Int&                   nlev,         // Number of levels
  const Int&                   nlevi,        // Number of levels on interface grid
  const Int&                   npbl,         // Maximum number of levels in pbl from surface
  const Int&                   nadv,         // Number of times to loop SHOC
  const Int&                   num_qtracers, // Number of tracers
  const Scalar&                dtime,        // SHOC timestep [s]
  // Runtime Parameters
  const Scalar&                lambda_low,
  const Scalar&                lambda_high,
  const Scalar&                lambda_slope,
  const Scalar&                lambda_thresh,
  const Scalar&                thl2tune,
  const Scalar&                qw2tune,
  const Scalar&                qwthl2tune,
  const Scalar&                w2tune,
  const Scalar&                length_fac,
  const Scalar&                c_diag_3rd_mom,
  const Scalar&                Ckh,
  const Scalar&                Ckm,
  const bool&                  shoc_1p5tke,
  const bool&                  do_3d_turb,
  const bool&                  extra_diags,
  const bool&                  use_emulated_moment_w2,
  const bool&                  use_emulated_moment_w3,
  // Input Variables
  const Scalar&                dx,
  const Scalar&                dy,
  const uview_1d<const Pack>& zt_grid,
  const uview_1d<const Pack>& zi_grid,
  const uview_1d<const Pack>& pres,
  const uview_1d<const Pack>& presi,
  const uview_1d<const Pack>& pdel,
  const uview_1d<const Pack>& thv,
  const uview_1d<const Pack>& w_field,
  const Scalar&                wthl_sfc,
  const Scalar&                wqw_sfc,
  const Scalar&                uw_sfc,
  const Scalar&                vw_sfc,
  const uview_1d<const Pack>& wtracer_sfc,
  const uview_1d<const Pack>& inv_exner,
  const Scalar&                phis,
  const uview_2d<const Pack>& shear_strain3d_components,
  const uview_1d<Pack>&       shear_strain3d,
  // Workspace/Local Variables
  const Workspace&             workspace,
  // Input/Output Variables
  const uview_1d<Pack>&       host_dse,
  const uview_1d<Pack>&       tke,
  const uview_1d<Pack>&       thetal,
  const uview_1d<Pack>&       qw,
  const uview_1d<Pack>&       u_wind,
  const uview_1d<Pack>&       v_wind,
  const uview_1d<Pack>&       wthv_sec,
  const uview_2d_strided<Pack>& qtracers,
  const uview_1d<Pack>&       tk,
  const uview_1d<Pack>&       shoc_cldfrac,
  const uview_1d<Pack>&       shoc_ql,
  // Output Variables
  Scalar&                      pblh,
  Scalar&                      ustar,
  Scalar&                      obklen,
  const uview_1d<Pack>&       shoc_ql2,
  const uview_1d<Pack>&       tkh,
  // Diagnostic Output Variables
  const uview_1d<Pack>&       shoc_cond,
  const uview_1d<Pack>&       shoc_evap,
  const uview_1d<Pack>&       shoc_mix,
  const uview_1d<Pack>&       w_sec,
  const uview_1d<Pack>&       thl_sec,
  const uview_1d<Pack>&       qw_sec,
  const uview_1d<Pack>&       qwthl_sec,
  const uview_1d<Pack>&       wthl_sec,
  const uview_1d<Pack>&       wqw_sec,
  const uview_1d<Pack>&       wtke_sec,
  const uview_1d<Pack>&       uw_sec,
  const uview_1d<Pack>&       vw_sec,
  const uview_1d<Pack>&       w3,
  const uview_1d<Pack>&       emulated_w_sec,
  const uview_1d<Pack>&       emulated_w3,
  const uview_1d<Pack>&       wqls_sec,
  const uview_1d<Pack>&       brunt,
  const uview_1d<Pack>&       isotropy,
  const Scalar&               uw_sfc_pert,
  const Scalar&               vw_sfc_pert,
  const uview_1d<Pack>&       um_pert,
  const uview_1d<Pack>&       vm_pert)
{

  // Define temporary variables
  uview_1d<Pack> rho_zt, shoc_qv, shoc_tabs, dz_zt, dz_zi;
  workspace.template take_many_and_reset<5>(
    {"rho_zt", "shoc_qv", "shoc_tabs", "dz_zt", "dz_zi"},
    {&rho_zt, &shoc_qv, &shoc_tabs, &dz_zt, &dz_zi});

  // Local scalars
  Scalar se_b{0},   ke_b{0},   wv_b{0}, wl_b{0},
         se_a{0},   ke_a{0},   wv_a{0}, wl_a{0},
         kbfs{0},   ustar2{0}, wstar{0};

  // Scalarize some views for single entry access
  const auto s_thetal  = ekat::scalarize(thetal);
  const auto s_shoc_ql = ekat::scalarize(shoc_ql);
  const auto s_shoc_qv = ekat::scalarize(shoc_qv);

  // Compute integrals of static energy, kinetic energy, water vapor, and liquid water
  // for the computation of total energy before SHOC is called.  This is for an
  // effort to conserve energy since liquid water potential temperature (which SHOC
  // conserves) and static energy (which E3SM conserves) are not exactly equal.
  shoc_energy_integrals(team,nlev,host_dse,pdel,qw,shoc_ql,u_wind,v_wind, // Input
                        se_b,ke_b,wv_b,wl_b);                             // Output

  for (Int t=0; t<nadv; ++t) {
    // Check TKE to make sure values lie within acceptable
    // bounds after host model performs horizontal advection
    check_tke(team,nlev, // Input
              tke);      // Input/Output

    // Define vertical grid arrays needed for
    // vertical derivatives in SHOC, also
    // define air density (rho_zt)
    shoc_grid(team,nlev,nlevi,      // Input
              zt_grid,zi_grid,pdel, // Input
              dz_zt,dz_zi,rho_zt);  // Output

    // Compute the planetary boundary layer height, which is an
    // input needed for the length scale calculation.

    // Update SHOC water vapor,
    // to be used by the next two routines
    compute_shoc_vapor(team,nlev,qw,shoc_ql, // Input
                       shoc_qv);             // Output

    // Update SHOC temperature
    compute_shoc_temperature(team,nlev,thetal,  // Input
                             shoc_ql,inv_exner, // Input
                             shoc_tabs);        // Output

    team.team_barrier();
    shoc_diag_obklen(uw_sfc,vw_sfc,     // Input
                     wthl_sfc, wqw_sfc, // Input
                     s_thetal(nlev-1),  // Input
                     s_shoc_ql(nlev-1), // Input
                     s_shoc_qv(nlev-1), // Input
                     ustar,kbfs,obklen); // Output

    pblintd(team,nlev,nlevi,npbl,     // Input
            zt_grid,zi_grid,thetal,   // Input
            shoc_ql,shoc_qv,u_wind,   // Input
            v_wind,ustar,obklen,kbfs, // Input
            shoc_cldfrac,             // Input
            workspace,                // Workspace
            pblh);                    // Output

    // Update the turbulent length scale
    shoc_length(team,nlev,nlevi,       // Input
                length_fac,            // Runtime Options
                dx,dy,                 // Input
                zt_grid,zi_grid,dz_zt, // Input
                tke,thv,               // Input
                workspace,             // Workspace
                brunt,shoc_mix);       // Output

    // Advance the SGS TKE equation
    shoc_tke(team,nlev,nlevi,dtime,               // Input
	     lambda_low,lambda_high,lambda_slope, // Runtime options
	     lambda_thresh,Ckh,Ckm,shoc_1p5tke,   // Runtime options
             do_3d_turb,                          // Runtime options
	     wthv_sec,shear_strain3d_components,  // Input
             shear_strain3d,                      // Input/Output
             shoc_mix,dz_zi,dz_zt,pres,shoc_tabs, // Input
             u_wind,v_wind,w_field,brunt,zt_grid, // Input
             zi_grid,pblh,                        // Input
             workspace,                           // Workspace
             tke,tk,tkh,                          // Input/Output
             isotropy);                           // Output

    // Update SHOC prognostic variables here
    // via implicit diffusion solver
    team.team_barrier();
    update_prognostics_implicit(team,nlev,nlevi,num_qtracers,dtime,dz_zt,   // Input
                                dz_zi,rho_zt,zt_grid,zi_grid,tk,tkh,uw_sfc, // Input
                                vw_sfc,wthl_sfc,wqw_sfc,wtracer_sfc,        // Input
                                workspace,                                  // Workspace
                                thetal,qw,qtracers,tke,u_wind,v_wind,       // Input/Output
                                uw_sfc_pert, vw_sfc_pert, um_pert, vm_pert);// Input/Output

    // Diagnose the second order moments
    diag_second_shoc_moments(team,nlev,nlevi,
                             thl2tune, qw2tune, qwthl2tune, w2tune,     // Runtime options
                             shoc_1p5tke,                               // Runtime options
                             thetal,qw,u_wind,v_wind,                   // Input
                             tke,isotropy,tkh,tk,dz_zi,zt_grid,zi_grid, // Input
                             shoc_mix,wthl_sfc,wqw_sfc,uw_sfc,vw_sfc,   // Input
                             ustar2,wstar,                              // Input/Output
                             workspace,                                 // Workspace
                             thl_sec,qw_sec,wthl_sec,wqw_sec,qwthl_sec, // Output
                             uw_sec,vw_sec,wtke_sec,w_sec);             // Output

    // Diagnose the third moment of vertical velocity,
    //  needed for the PDF closure
    diag_third_shoc_moments(team,nlev,nlevi,
                            c_diag_3rd_mom,shoc_1p5tke,             // Runtime options
                            w_sec,thl_sec,wthl_sec,                 // Input
                            isotropy,brunt,thetal,tke,dz_zt,dz_zi,  // Input
                            zt_grid,zi_grid,                        // Input
                            workspace,                              // Workspace
                            w3);                                    // Output

    if (use_emulated_moment_w2 || use_emulated_moment_w3) {
      const Scalar min_emulated_w_sec = w2tune * (Scalar(2) / Scalar(3)) * SC::mintke;
      const auto w3clip = scream::shoc::Constants<Scalar>::w3clip;
      uview_1d<Pack> emulated_w_sec_zi;
      const Int nlev_pack = ekat::npack<Pack>(nlev);

      if (use_emulated_moment_w2) {
        Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev_pack),
                             [&] (const Int& k) {
          const auto active = zi_grid(k) < 8000;
          const auto w2 = ekat::min(Scalar(2) * tke(k),
                                    ekat::max(min_emulated_w_sec, emulated_w_sec(k)));
          w_sec(k).set(active, w2);
        });
      }

      team.team_barrier();
      if (use_emulated_moment_w3) {
        workspace.template take_many_contiguous_unsafe<1>(
          {"emulated_w_sec_zi"}, {&emulated_w_sec_zi});
        linear_interp(team, zt_grid, zi_grid, w_sec, emulated_w_sec_zi,
                      nlev, nlevi, (Scalar(2) / Scalar(3)) * SC::mintke);
        Kokkos::parallel_for(Kokkos::TeamVectorRange(team, ekat::npack<Pack>(nlevi)),
                             [&] (const Int& k) {
          const auto active = zi_grid(k) < 8000;
          const auto w2 = emulated_w_sec_zi(k);
          const auto cond = w3clip * ekat::sqrt(Scalar(2) * ekat::cube(w2));
          const auto emulated_w3_value = emulated_w3(k);
          Pack tsign(1);
          tsign.set(emulated_w3_value < 0, -1);
          const auto exceeds_limit = tsign * emulated_w3_value > cond;
          w3(k).set(active, emulated_w3_value);
          w3(k).set(active && exceeds_limit, tsign * cond);
        });
        team.team_barrier();
        workspace.template release_many_contiguous<1>({&emulated_w_sec_zi});
      }
      team.team_barrier();
    }

    // Call the PDF to close on SGS cloud and turbulence
    team.team_barrier();
    shoc_assumed_pdf(team,nlev,nlevi,thetal,qw,w_field,thl_sec,qw_sec, // Input
                     dtime,extra_diags,                                //
                     wthl_sec,w_sec,wqw_sec,qwthl_sec,w3,pres,         // Input
                     zt_grid, zi_grid,                                 // Input
                     workspace,                                        // Workspace
                     shoc_cond,shoc_evap,                              // Output
                     shoc_cldfrac,shoc_ql,wqls_sec,wthv_sec,shoc_ql2); // Ouptut

    // Check TKE to make sure values lie within acceptable
    // bounds after vertical advection, etc.
    check_tke(team,nlev,tke);
  }

  // End SHOC parameterization

  // Use SHOC outputs to update the host model
  // temperature
  update_host_dse(team,nlev,thetal,shoc_ql, // Input
                  inv_exner,zt_grid,phis,   // Input
                  host_dse);                // Output

  team.team_barrier();
  shoc_energy_integrals(team,nlev,host_dse,pdel,  // Input
                        qw,shoc_ql,u_wind,v_wind, // Input
                        se_a,ke_a,wv_a,wl_a);     // Output

  shoc_energy_fixer(team,nlev,nlevi,dtime,nadv,zt_grid,zi_grid, // Input
                    se_b,ke_b,wv_b,wl_b,se_a,ke_a,wv_a,wl_a,    // Input
                    wthl_sfc,wqw_sfc,rho_zt,tke,presi,          // Input
                    workspace,                                  // Workspace
                    host_dse);                                  // Output

  // Remaining code is to diagnose certain quantities
  // related to PBL.  No answer changing subroutines
  // should be placed at this point onward.

  // Update PBLH, as other routines outside of SHOC
  // may require this variable.

  // Update SHOC water vapor, to be used by the next two routines
  compute_shoc_vapor(team,nlev,qw,shoc_ql, // Input
                     shoc_qv);             // Output

  team.team_barrier();
  shoc_diag_obklen(uw_sfc,vw_sfc,      // Input
                   wthl_sfc,wqw_sfc,   // Input
                   s_thetal(nlev-1),   // Input
                   s_shoc_ql(nlev-1),  // Input
                   s_shoc_qv(nlev-1),  // Input
                   ustar,kbfs,obklen); // Output

  pblintd(team,nlev,nlevi,npbl,zt_grid,   // Input
          zi_grid,thetal,shoc_ql,shoc_qv, // Input
          u_wind,v_wind,ustar,obklen,     // Input
          kbfs,shoc_cldfrac,              // Input
          workspace,                      // Workspace
          pblh);                          // Output

  // Release temporary variables from the workspace
  workspace.template release_many_contiguous<5>(
    {&rho_zt, &shoc_qv, &shoc_tabs, &dz_zt, &dz_zi});
}
#else
template<typename S, typename D>
void Functions<S,D>::shoc_main_internal(
  const Int&                   shcol,        // Number of columns
  const Int&                   nlev,         // Number of levels
  const Int&                   nlevi,        // Number of levels on interface grid
  const Int&                   npbl,         // Maximum number of levels in pbl from surface
  const Int&                   nadv,         // Number of times to loop SHOC
  const Int&                   num_qtracers, // Number of tracers
  const Scalar&                dtime,        // SHOC timestep [s]
  // Runtime Parameters
  const Scalar&                lambda_low,
  const Scalar&                lambda_high,
  const Scalar&                lambda_slope,
  const Scalar&                lambda_thresh,
  const Scalar&                thl2tune,
  const Scalar&                qw2tune,
  const Scalar&                qwthl2tune,
  const Scalar&                w2tune,
  const Scalar&                length_fac,
  const Scalar&                c_diag_3rd_mom,
  const Scalar&                Ckh,
  const Scalar&                Ckm,
  const bool&                  shoc_1p5tke,
  const bool&                  do_3d_turb,
  const bool&                  extra_diags,
  const bool&                  use_emulated_moment_w2,
  const bool&                  use_emulated_moment_w3,
  // Input Variables
  const view_1d<const Scalar>& dx,
  const view_1d<const Scalar>& dy,
  const view_2d<const Pack>& zt_grid,
  const view_2d<const Pack>& zi_grid,
  const view_2d<const Pack>& pres,
  const view_2d<const Pack>& presi,
  const view_2d<const Pack>& pdel,
  const view_2d<const Pack>& thv,
  const view_2d<const Pack>& w_field,
  const view_1d<const Scalar>& wthl_sfc,
  const view_1d<const Scalar>& wqw_sfc,
  const view_1d<const Scalar>& uw_sfc,
  const view_1d<const Scalar>& vw_sfc,
  const view_2d<const Pack>& wtracer_sfc,
  const view_2d<const Pack>& inv_exner,
  const view_1d<const Scalar>& phis,
  const view_3d<const Pack>& shear_strain3d_components,
  const view_2d<Pack>& shear_strain3d,
  // Workspace Manager
  WorkspaceMgr&      workspace_mgr,
  // Input/Output Variables
  const view_2d<Pack>&       host_dse,
  const view_2d<Pack>&       tke,
  const view_2d<Pack>&       thetal,
  const view_2d<Pack>&       qw,
  const uview_2d<Pack>&      u_wind,
  const uview_2d<Pack>&      v_wind,
  const view_2d<Pack>&       wthv_sec,
  const view_3d_strided<Pack>& qtracers,
  const view_2d<Pack>&       tk,
  const view_2d<Pack>&       shoc_cldfrac,
  const view_2d<Pack>&       shoc_ql,
  // Output Variables
  const view_1d<Scalar>&      pblh,
  const view_1d<Scalar>&      ustar,
  const view_1d<Scalar>&      obklen,
  const view_2d<Pack>&       shoc_ql2,
  const view_2d<Pack>&       tkh,
  // Diagnostic Output Variables
  const view_2d<Pack>&       shoc_cond,
  const view_2d<Pack>&       shoc_evap,
  const view_2d<Pack>&       shoc_mix,
  const view_2d<Pack>&       w_sec,
  const view_2d<Pack>&       thl_sec,
  const view_2d<Pack>&       qw_sec,
  const view_2d<Pack>&       qwthl_sec,
  const view_2d<Pack>&       wthl_sec,
  const view_2d<Pack>&       wqw_sec,
  const view_2d<Pack>&       wtke_sec,
  const view_2d<Pack>&       uw_sec,
  const view_2d<Pack>&       vw_sec,
  const view_2d<Pack>&       w3,
  const view_2d<Pack>&       emulated_w_sec,
  const view_2d<Pack>&       emulated_w3,
  const view_2d<Pack>&       wqls_sec,
  const view_2d<Pack>&       brunt,
  const view_2d<Pack>&       isotropy,
  const view_1d<const Scalar>& uw_sfc_pert,
  const view_1d<const Scalar>& vw_sfc_pert,
  const view_2d<Pack>&       um_pert,
  const view_2d<Pack>&       vm_pert,
  // Temporaries
  const view_1d<Scalar>& se_b,
  const view_1d<Scalar>& ke_b,
  const view_1d<Scalar>& wv_b,
  const view_1d<Scalar>& wl_b,
  const view_1d<Scalar>& se_a,
  const view_1d<Scalar>& ke_a,
  const view_1d<Scalar>& wv_a,
  const view_1d<Scalar>& wl_a,
  const view_1d<Scalar>& kbfs,
  const view_1d<Scalar>& ustar2,
  const view_1d<Scalar>& wstar,
  const view_2d<Pack>& rho_zt,
  const view_2d<Pack>& shoc_qv,
  const view_2d<Pack>& shoc_tabs,
  const view_2d<Pack>& dz_zt,
  const view_2d<Pack>& dz_zi)
{
  // Scalarize some views for single entry access
  const auto s_thetal  = ekat::scalarize(thetal);
  const auto s_shoc_ql = ekat::scalarize(shoc_ql);
  const auto s_shoc_qv = ekat::scalarize(shoc_qv);

  // Compute integrals of static energy, kinetic energy, water vapor, and liquid water
  // for the computation of total energy before SHOC is called.  This is for an
  // effort to conserve energy since liquid water potential temperature (which SHOC
  // conserves) and static energy (which E3SM conserves) are not exactly equal.
  shoc_energy_integrals_disp(shcol,nlev,host_dse,pdel,qw,shoc_ql,u_wind,v_wind,
                             se_b, ke_b, wv_b, wl_b); // Input

  for (Int t=0; t<nadv; ++t) {
    // Check TKE to make sure values lie within acceptable
    // bounds after host model performs horizontal advection
    check_tke_disp(shcol,nlev, // Input
                   tke);      // Input/Output

    // Define vertical grid arrays needed for
    // vertical derivatives in SHOC, also
    // define air density (rho_zt)
    shoc_grid_disp(shcol,nlev,nlevi,      // Input
                   zt_grid,zi_grid,pdel, // Input
                   dz_zt,dz_zi,rho_zt);  // Output

    // Compute the planetary boundary layer height, which is an
    // input needed for the length scale calculation.

    // Update SHOC water vapor,
    // to be used by the next two routines
    compute_shoc_vapor_disp(shcol,nlev,qw,shoc_ql, // Input
                            shoc_qv);             // Output

    // Update SHOC temperature
    compute_shoc_temperature_disp(shcol,nlev,thetal,  // Input
                                  shoc_ql,inv_exner, // Input
                                  shoc_tabs);        // Output

    shoc_diag_obklen_disp(shcol, nlev,
                          uw_sfc,vw_sfc,     // Input
                          wthl_sfc, wqw_sfc, // Input
                          s_thetal,  // Input
                          s_shoc_ql, // Input
                          s_shoc_qv, // Input
                          ustar,kbfs,obklen); // Output

    pblintd_disp(shcol,nlev,nlevi,npbl,    // Input
                 zt_grid,zi_grid,thetal,   // Input
                 shoc_ql,shoc_qv,u_wind,   // Input
                 v_wind,ustar,obklen,kbfs, // Input
                 shoc_cldfrac,             // Input
                 workspace_mgr,            // Workspace mgr
                 pblh);                    // Output

    // Update the turbulent length scale
    shoc_length_disp(shcol,nlev,nlevi,      // Input
                     length_fac,            // Runtime Options
                     dx,dy,                 // Input
                     zt_grid,zi_grid,dz_zt, // Input
                     tke,thv,               // Input
                     workspace_mgr,         // Workspace mgr
                     brunt,shoc_mix);       // Output

    shoc_tke_disp(shcol,nlev,nlevi,dtime,               // Input
	          lambda_low,lambda_high,lambda_slope,  // Runtime options
		  lambda_thresh,Ckh,Ckm,shoc_1p5tke,    // Runtime options
                  do_3d_turb,                           // Runtime options
                  wthv_sec,shear_strain3d_components,   // Input
                  shear_strain3d,                       // Input/Output
                  shoc_mix,dz_zi,dz_zt,pres,shoc_tabs,  // Input
                  u_wind,v_wind,w_field,brunt,zt_grid,  // Input
                  zi_grid,pblh,                         // Input
                  workspace_mgr,                        // Workspace mgr
                  tke,tk,tkh,                           // Input/Output
                  isotropy);                            // Output

    // Update SHOC prognostic variables here
    // via implicit diffusion solver
    update_prognostics_implicit_disp(shcol,nlev,nlevi,num_qtracers,dtime,dz_zt,  // Input
                                     dz_zi,rho_zt,zt_grid,zi_grid,tk,tkh,uw_sfc, // Input
                                     vw_sfc,wthl_sfc,wqw_sfc,wtracer_sfc,        // Input
                                     workspace_mgr,                              // Workspace mgr
                                     thetal,qw,qtracers,tke,u_wind,v_wind,       // Input/Output
                                     uw_sfc_pert, vw_sfc_pert, um_pert, vm_pert);// Input/Output

    // Diagnose the second order moments
    diag_second_shoc_moments_disp(shcol,nlev,nlevi,
                                  thl2tune, qw2tune, qwthl2tune, w2tune,     // Runtime options
                                  shoc_1p5tke,                               // Runtime options
                                  thetal,qw,u_wind,v_wind,                   // Input
                                  tke,isotropy,tkh,tk,dz_zi,zt_grid,zi_grid, // Input
                                  shoc_mix,wthl_sfc,wqw_sfc,uw_sfc,vw_sfc,   // Input
                                  ustar2,wstar,                              // Input/Output
                                  workspace_mgr,                             // Workspace
                                  thl_sec,qw_sec,wthl_sec,wqw_sec,qwthl_sec, // Output
                                  uw_sec,vw_sec,wtke_sec,w_sec);             // Output

    // Diagnose the third moment of vertical velocity,
    //  needed for the PDF closure
    diag_third_shoc_moments_disp(shcol,nlev,nlevi,
                                 c_diag_3rd_mom,shoc_1p5tke,             // Runtime options
                                 w_sec,thl_sec,wthl_sec,                 // Input
                                 isotropy,brunt,thetal,tke,dz_zt,dz_zi,  // Input
                                 zt_grid,zi_grid,                        // Input
                                 workspace_mgr,                          // Workspace mgr
                                 w3);                                    // Output

    if (use_emulated_moment_w2 || use_emulated_moment_w3) {
      const Scalar min_emulated_w_sec = w2tune * (Scalar(2) / Scalar(3)) * SC::mintke;
      const auto w3clip = scream::shoc::Constants<Scalar>::w3clip;
      view_2d<Pack> emulated_w_sec_zi;
      if (use_emulated_moment_w2) {
        Kokkos::parallel_for(shcol*nlev, KOKKOS_LAMBDA(const int idx) {
          const int i = idx/nlev;
          const int k = idx%nlev;
          const auto active = zi_grid(i,k/Pack::n)[k%Pack::n] < 8000;
          if (active) {
            w_sec(i,k/Pack::n)[k%Pack::n] = Kokkos::min(
              Scalar(2) * tke(i,k/Pack::n)[k%Pack::n],
              Kokkos::max(min_emulated_w_sec,
                          emulated_w_sec(i,k/Pack::n)[k%Pack::n]));
          }
        });
      }
      if (use_emulated_moment_w3) {
        emulated_w_sec_zi = view_2d<Pack>("shoc_emulated_w_sec_zi", shcol,
                                          ekat::npack<Pack>(nlevi));
        Kokkos::parallel_for(shcol*nlevi, KOKKOS_LAMBDA(const int idx) {
          const int i = idx/nlevi;
          const int k = idx%nlevi;
          const int kup = k == 0 ? 0 : (k >= nlev ? nlev - 2 : k - 1);
          const int klo = k == 0 ? 1 : (k >= nlev ? nlev - 1 : k);
          const int kup_pack = kup/Pack::n;
          const int kup_lane = kup%Pack::n;
          const int klo_pack = klo/Pack::n;
          const int klo_lane = klo%Pack::n;
          const auto xup = zt_grid(i,kup_pack)[kup_lane];
          const auto xlo = zt_grid(i,klo_pack)[klo_lane];
          const auto yup = w_sec(i,kup_pack)[kup_lane];
          const auto ylo = w_sec(i,klo_pack)[klo_lane];
          const auto x = zi_grid(i,k/Pack::n)[k%Pack::n];
          auto value = yup + (ylo - yup) * (x - xup) / (xlo - xup);
          value = value < (Scalar(2) / Scalar(3)) * SC::mintke
                    ? (Scalar(2) / Scalar(3)) * SC::mintke : value;
          emulated_w_sec_zi(i,k/Pack::n)[k%Pack::n] = value;
        });
        Kokkos::fence();
        Kokkos::parallel_for(shcol*nlevi, KOKKOS_LAMBDA(const int idx) {
          const int i = idx/nlevi;
          const int k = idx%nlevi;
          const auto active = zi_grid(i,k/Pack::n)[k%Pack::n] < 8000;
          const auto theterm = emulated_w_sec_zi(i,k/Pack::n)[k%Pack::n];
          const auto cond = w3clip * Kokkos::sqrt(
            Scalar(2) * theterm * theterm * theterm);
          const auto emulated_w3_value = emulated_w3(i,k/Pack::n)[k%Pack::n];
          const auto tsign = emulated_w3_value < 0 ? Scalar(-1) : Scalar(1);
          if (active) {
            w3(i,k/Pack::n)[k%Pack::n] =
              tsign * emulated_w3_value > cond ? tsign * cond : emulated_w3_value;
          }
        });
      }
      Kokkos::fence();
    }

    // Call the PDF to close on SGS cloud and turbulence
    shoc_assumed_pdf_disp(shcol,nlev,nlevi,thetal,qw,w_field,thl_sec,qw_sec, // Input
                          dtime,extra_diags,                                // Runtime options
                          wthl_sec,w_sec,wqw_sec,qwthl_sec,w3,pres,         // Input
                          zt_grid, zi_grid,                                 // Input
                          workspace_mgr,                                    // Workspace mgr
                          shoc_cond,shoc_evap,                              // Output
                          shoc_cldfrac,shoc_ql,wqls_sec,wthv_sec,shoc_ql2); // Ouptut

    // Check TKE to make sure values lie within acceptable
    // bounds after vertical advection, etc.
    check_tke_disp(shcol,nlev,tke);
  }

  // End SHOC parameterization

  // Use SHOC outputs to update the host model
  // temperature
  update_host_dse_disp(shcol,nlev,thetal,shoc_ql, // Input
                       inv_exner,zt_grid,phis,   // Input
                       host_dse);                // Output

  shoc_energy_integrals_disp(shcol,nlev,host_dse,pdel,  // Input
                        qw,shoc_ql,u_wind,v_wind, // Input
                        se_a,ke_a,wv_a,wl_a);     // Output

  shoc_energy_fixer_disp(shcol,nlev,nlevi,dtime,nadv,zt_grid,zi_grid, // Input
                         se_b,ke_b,wv_b,wl_b,se_a,ke_a,wv_a,wl_a,    // Input
                         wthl_sfc,wqw_sfc,rho_zt,tke,presi,          // Input
                         workspace_mgr,                              // Workspace
                         host_dse);                                  // Output

  // Remaining code is to diagnose certain quantities
  // related to PBL.  No answer changing subroutines
  // should be placed at this point onward.

  // Update PBLH, as other routines outside of SHOC
  // may require this variable.

  // Update SHOC water vapor, to be used by the next two routines
  compute_shoc_vapor_disp(shcol,nlev,qw,shoc_ql, // Input
                          shoc_qv);             // Output

  shoc_diag_obklen_disp(shcol, nlev, uw_sfc,vw_sfc,      // Input
                        wthl_sfc,wqw_sfc,   // Input
                        s_thetal,   // Input
                        s_shoc_ql,  // Input
                        s_shoc_qv,  // Input
                        ustar,kbfs,obklen); // Output

  pblintd_disp(shcol,nlev,nlevi,npbl,zt_grid,   // Input
               zi_grid,thetal,shoc_ql,shoc_qv, // Input
               u_wind,v_wind,ustar,obklen,     // Input
               kbfs,shoc_cldfrac,              // Input
               workspace_mgr,                  // Workspace mgr
               pblh);                          // Output
}
#endif

template<typename S, typename D>
Int Functions<S,D>::shoc_main(
  const Int&               shcol,               // Number of SHOC columns in the array
  const Int&               nlev,                // Number of levels
  const Int&               nlevi,               // Number of levels on interface grid
  const Int&               npbl,                // Maximum number of levels in pbl from surface
  const Int&               nadv,                // Number of times to loop SHOC
  const Int&               num_qtracers,        // Number of tracers
  const Scalar&            dtime,               // SHOC timestep [s]
  WorkspaceMgr&            workspace_mgr,       // WorkspaceManager for local variables
  const SHOCRuntime&       shoc_runtime,        // Runtime Options
  const SHOCInput&         shoc_input,          // Input
  const SHOCInputOutput&   shoc_input_output,   // Input/Output
  const SHOCOutput&        shoc_output,         // Output
  const SHOCHistoryOutput& shoc_history_output  // Output (diagnostic)
#ifdef SCREAM_SHOC_SMALL_KERNELS
  , const SHOCTemporaries& shoc_temporaries     // Temporaries for small kernels
#endif
                              )
{
  // Start timer
  auto start = std::chrono::steady_clock::now();

  // Runtime options
  const Scalar lambda_low    = shoc_runtime.lambda_low;
  const Scalar lambda_high   = shoc_runtime.lambda_high;
  const Scalar lambda_slope  = shoc_runtime.lambda_slope;
  const Scalar lambda_thresh = shoc_runtime.lambda_thresh;
  const Scalar thl2tune      = shoc_runtime.thl2tune;
  const Scalar qw2tune       = shoc_runtime.qw2tune;
  const Scalar qwthl2tune    = shoc_runtime.qwthl2tune;
  const Scalar w2tune        = shoc_runtime.w2tune;
  const Scalar length_fac    = shoc_runtime.length_fac;
  const Scalar c_diag_3rd_mom = shoc_runtime.c_diag_3rd_mom;
  const Scalar Ckh           = shoc_runtime.Ckh;
  const Scalar Ckm           = shoc_runtime.Ckm;
  const bool   shoc_1p5tke   = shoc_runtime.shoc_1p5tke;
  const bool   extra_diags   = shoc_runtime.extra_diags;
  const bool   do_3d_turb    = shoc_runtime.do_3d_turb;

#ifndef SCREAM_SHOC_SMALL_KERNELS
  using ExeSpace = typename KT::ExeSpace;
  using TPF      = ekat::TeamPolicyFactory<ExeSpace>;

  // SHOC main loop
  const auto nlev_packs = ekat::npack<Pack>(nlev);
  const auto policy = TPF::get_default_team_policy(shcol, nlev_packs);
  Kokkos::parallel_for(policy, KOKKOS_LAMBDA(const MemberType& team) {
    const Int i = team.league_rank();

    auto workspace = workspace_mgr.get_workspace(team);

    const Scalar dx_s{shoc_input.dx(i)};
    const Scalar dy_s{shoc_input.dy(i)};
    const Scalar wthl_sfc_s{shoc_input.wthl_sfc(i)};
    const Scalar wqw_sfc_s{shoc_input.wqw_sfc(i)};
    const Scalar uw_sfc_s{shoc_input.uw_sfc(i)};
    const Scalar vw_sfc_s{shoc_input.vw_sfc(i)};
    const Scalar uw_sfc_pert_s{shoc_input.uw_sfc_pert(i)};
    const Scalar vw_sfc_pert_s{shoc_input.vw_sfc_pert(i)};
    const Scalar phis_s{shoc_input.phis(i)};
    Scalar pblh_s{0};
    Scalar ustar_s{0};
    Scalar obklen_s{0};

    const auto zt_grid_s      = ekat::subview(shoc_input.zt_grid, i);
    const auto zi_grid_s      = ekat::subview(shoc_input.zi_grid, i);
    const auto pres_s         = ekat::subview(shoc_input.pres, i);
    const auto presi_s        = ekat::subview(shoc_input.presi, i);
    const auto pdel_s         = ekat::subview(shoc_input.pdel, i);
    const auto thv_s          = ekat::subview(shoc_input.thv, i);
    const auto w_field_s      = ekat::subview(shoc_input.w_field, i);
    const auto wtracer_sfc_s  = ekat::subview(shoc_input.wtracer_sfc, i);
    const auto inv_exner_s    = ekat::subview(shoc_input.inv_exner, i);
    uview_2d<const Pack> shear_strain3d_components_s;
    if (do_3d_turb) {
      shear_strain3d_components_s =
        Kokkos::subview(shoc_input.shear_strain3d_components, i, Kokkos::ALL(), Kokkos::ALL());
    }
    const auto shear_strain3d_s = ekat::subview(shoc_input.shear_strain3d, i);
    const auto host_dse_s     = ekat::subview(shoc_input_output.host_dse, i);
    const auto tke_s          = ekat::subview(shoc_input_output.tke, i);
    const auto thetal_s       = ekat::subview(shoc_input_output.thetal, i);
    const auto qw_s           = ekat::subview(shoc_input_output.qw, i);
    const auto wthv_sec_s     = ekat::subview(shoc_input_output.wthv_sec, i);
    const auto tk_s           = ekat::subview(shoc_input_output.tk, i);
    const auto shoc_cldfrac_s = ekat::subview(shoc_input_output.shoc_cldfrac, i);
    const auto shoc_ql_s      = ekat::subview(shoc_input_output.shoc_ql, i);
    const auto um_pert_s      = ekat::subview(shoc_input_output.um_pert, i);
    const auto vm_pert_s      = ekat::subview(shoc_input_output.vm_pert, i);
    const auto shoc_ql2_s     = ekat::subview(shoc_output.shoc_ql2, i);
    const auto tkh_s          = ekat::subview(shoc_output.tkh, i);
    const auto shoc_cond_s    = ekat::subview(shoc_history_output.shoc_cond, i);
    const auto shoc_evap_s    = ekat::subview(shoc_history_output.shoc_evap, i);
    const auto shoc_mix_s     = ekat::subview(shoc_history_output.shoc_mix, i);
    const auto w_sec_s        = ekat::subview(shoc_history_output.w_sec, i);
    const auto thl_sec_s      = ekat::subview(shoc_history_output.thl_sec, i);
    const auto qw_sec_s       = ekat::subview(shoc_history_output.qw_sec, i);
    const auto qwthl_sec_s    = ekat::subview(shoc_history_output.qwthl_sec, i);
    const auto wthl_sec_s     = ekat::subview(shoc_history_output.wthl_sec, i);
    const auto wqw_sec_s      = ekat::subview(shoc_history_output.wqw_sec, i);
    const auto wtke_sec_s     = ekat::subview(shoc_history_output.wtke_sec, i);
    const auto uw_sec_s       = ekat::subview(shoc_history_output.uw_sec, i);
    const auto vw_sec_s       = ekat::subview(shoc_history_output.vw_sec, i);
    const auto w3_s           = ekat::subview(shoc_history_output.w3, i);
    const auto emulated_w_sec_s = ekat::subview(shoc_history_output.emulated_w_sec, i);
    const auto emulated_w3_s    = ekat::subview(shoc_history_output.emulated_w3, i);
    const auto wqls_sec_s     = ekat::subview(shoc_history_output.wqls_sec, i);
    const auto brunt_s        = ekat::subview(shoc_history_output.brunt, i);
    const auto isotropy_s     = ekat::subview(shoc_history_output.isotropy, i);

    const auto u_wind_s   = Kokkos::subview(shoc_input_output.horiz_wind, i, 0, Kokkos::ALL());
    const auto v_wind_s   = Kokkos::subview(shoc_input_output.horiz_wind, i, 1, Kokkos::ALL());
    const auto qtracers_s = Kokkos::subview(shoc_input_output.qtracers, i, Kokkos::ALL(), Kokkos::ALL());

    shoc_main_internal(team, nlev, nlevi, npbl, nadv, num_qtracers, dtime,
	               lambda_low, lambda_high, lambda_slope, lambda_thresh,  // Runtime options
                       thl2tune, qw2tune, qwthl2tune, w2tune, length_fac,     // Runtime options
                       c_diag_3rd_mom, Ckh, Ckm, shoc_1p5tke,                 // Runtime options
                       do_3d_turb, extra_diags,
                       shoc_runtime.use_emulated_moment_w2,
                       shoc_runtime.use_emulated_moment_w3, // Runtime options
                       dx_s, dy_s, zt_grid_s, zi_grid_s,                      // Input
                       pres_s, presi_s, pdel_s, thv_s, w_field_s,             // Input
                       wthl_sfc_s, wqw_sfc_s, uw_sfc_s, vw_sfc_s,             // Input
                       wtracer_sfc_s, inv_exner_s, phis_s,                    // Input
                       shear_strain3d_components_s, shear_strain3d_s,         // Input/Output
                       workspace,                                             // Workspace
                       host_dse_s, tke_s, thetal_s, qw_s, u_wind_s, v_wind_s, // Input/Output
                       wthv_sec_s, qtracers_s, tk_s, shoc_cldfrac_s,          // Input/Output
                       shoc_ql_s,                                             // Input/Output
                       pblh_s, ustar_s, obklen_s, shoc_ql2_s, tkh_s,          // Output
                       shoc_cond_s, shoc_evap_s,                              // Diagnostic Output Variables
                       shoc_mix_s, w_sec_s, thl_sec_s, qw_sec_s, qwthl_sec_s, // Diagnostic Output Variables
                       wthl_sec_s, wqw_sec_s, wtke_sec_s, uw_sec_s, vw_sec_s, // Diagnostic Output Variables
                       w3_s, emulated_w_sec_s, emulated_w3_s, wqls_sec_s, brunt_s, isotropy_s, // Diagnostic Output Variables
                       uw_sfc_pert_s, vw_sfc_pert_s, um_pert_s, vm_pert_s);

    shoc_output.pblh(i) = pblh_s;
    shoc_output.ustar(i) = ustar_s;
    shoc_output.obklen(i) = obklen_s;
  });
  Kokkos::fence();
#else
  const auto u_wind_s   = Kokkos::subview(shoc_input_output.horiz_wind, Kokkos::ALL(), 0, Kokkos::ALL());
  const auto v_wind_s   = Kokkos::subview(shoc_input_output.horiz_wind, Kokkos::ALL(), 1, Kokkos::ALL());

  shoc_main_internal(shcol, nlev, nlevi, npbl, nadv, num_qtracers, dtime,
    lambda_low, lambda_high, lambda_slope, lambda_thresh,  // Runtime options
    thl2tune, qw2tune, qwthl2tune, w2tune, length_fac,     // Runtime options
    c_diag_3rd_mom, Ckh, Ckm, shoc_1p5tke, do_3d_turb, extra_diags,
    shoc_runtime.use_emulated_moment_w2,
    shoc_runtime.use_emulated_moment_w3,                                  // Runtime options
    shoc_input.dx, shoc_input.dy, shoc_input.zt_grid, shoc_input.zi_grid, // Input
    shoc_input.pres, shoc_input.presi, shoc_input.pdel, shoc_input.thv, shoc_input.w_field, // Input
    shoc_input.wthl_sfc, shoc_input.wqw_sfc, shoc_input.uw_sfc, shoc_input.vw_sfc, // Input
    shoc_input.wtracer_sfc, shoc_input.inv_exner, shoc_input.phis,
    shoc_input.shear_strain3d_components, shoc_input.shear_strain3d, // Input/Output
    workspace_mgr, // Workspace Manager
    shoc_input_output.host_dse, shoc_input_output.tke, shoc_input_output.thetal, shoc_input_output.qw, u_wind_s, v_wind_s, // Input/Output
    shoc_input_output.wthv_sec, shoc_input_output.qtracers, shoc_input_output.tk, shoc_input_output.shoc_cldfrac, // Input/Output
    shoc_input_output.shoc_ql, // Input/Output
    shoc_output.pblh, shoc_output.ustar, shoc_output.obklen, shoc_output.shoc_ql2, shoc_output.tkh, // Output
    shoc_history_output.shoc_cond, shoc_history_output.shoc_evap,
    shoc_history_output.shoc_mix, shoc_history_output.w_sec, shoc_history_output.thl_sec, shoc_history_output.qw_sec, shoc_history_output.qwthl_sec, // Diagnostic Output Variables
    shoc_history_output.wthl_sec, shoc_history_output.wqw_sec, shoc_history_output.wtke_sec, shoc_history_output.uw_sec, shoc_history_output.vw_sec, // Diagnostic Output Variables
    shoc_history_output.w3, shoc_history_output.emulated_w_sec, shoc_history_output.emulated_w3,
    shoc_history_output.wqls_sec, shoc_history_output.brunt, shoc_history_output.isotropy, // Diagnostic Output Variables
    shoc_input.uw_sfc_pert, shoc_input.vw_sfc_pert, shoc_input_output.um_pert, shoc_input_output.vm_pert,
    // Temporaries
    shoc_temporaries.se_b, shoc_temporaries.ke_b, shoc_temporaries.wv_b, shoc_temporaries.wl_b,
    shoc_temporaries.se_a, shoc_temporaries.ke_a, shoc_temporaries.wv_a, shoc_temporaries.wl_a,
    shoc_temporaries.kbfs, shoc_temporaries.ustar2,
    shoc_temporaries.wstar, shoc_temporaries.rho_zt, shoc_temporaries.shoc_qv,
    shoc_temporaries.tabs, shoc_temporaries.dz_zt, shoc_temporaries.dz_zi);
#endif

  auto finish = std::chrono::steady_clock::now();
  auto duration = std::chrono::duration_cast<std::chrono::microseconds>(finish - start);
  return duration.count();
}

} // namespace shoc
} // namespace scream

#endif
