#ifndef ZM_ZM_CONV_MCSP_TEND_IMPL_HPP
#define ZM_ZM_CONV_MCSP_TEND_IMPL_HPP

#include "zm_functions.hpp" // for ETI only but harmless for GPU

namespace scream {
namespace zm {

/*
 * Implementation of zm zm_conv_mcsp_tend. Clients should NOT
 * #include this file, but include zm_functions.hpp instead.
 */

template<typename S, typename D>
KOKKOS_FUNCTION
void Functions<S,D>::zm_conv_mcsp_tend(
  // Inputs
  const MemberType& team,
  const Workspace& workspace,
  const ZmRuntimeOpt& runtime_opt,
  const Int& pver, // number of mid-point vertical levels
  const Int& pverp, // number of interface vertical levels
  const Real& ztodt, // physics time step
  const Int& cldtop_klev, // cloud top level index (sentinel -1 when inactive)
  const uview_1d<const Real>& state_pmid, // physics state mid-point pressure
  const uview_1d<const Real>& state_pint, // physics state interface pressure
  const uview_1d<const Real>& state_pdel, // physics state pressure thickness
  const uview_1d<const Real>& state_s, // physics state dry energy
  const uview_1d<const Real>& state_q, // physics state specific humidity (before the ZM tendency)
  const uview_1d<const Real>& state_u, // physics state u momentum
  const uview_1d<const Real>& state_v, // physics state v momentum
  const Real& shear_u, // zonal component of storm-relative shear
  const Real& shear_v, // meridional component of storm-relative shear
  const uview_1d<const Real>& ptend_zm_s, // input ZM tendency for dry energy (DSE)
  const uview_1d<const Real>& ptend_zm_q, // input ZM tendency for specific humidity (qv)
  // Inputs/Outputs
  const uview_1d<Real>& ptend_s, // output tendency of DSE
  const uview_1d<Real>& ptend_q, // output tendency of qv
  const uview_1d<Real>& ptend_u, // output tendency of u-wind
  const uview_1d<Real>& ptend_v, // output tendency of v-wind
  // Outputs
  const uview_1d<Real>& mcsp_ds_out, // final MCSP tendency for DSE
  const uview_1d<Real>& mcsp_dq_out, // final MCSP tendency for qv
  const uview_1d<Real>& mcsp_du_out, // final MCSP tendency for u wind
  const uview_1d<Real>& mcsp_dv_out, // final MCSP tendency for v wind
  Real& mcsp_freq, // MSCP frequency for output
  Real& mcsp_shear, // shear used to check against threshold
  Real& zm_depth) // pressure depth of ZM heating
{
  //----------------------------------------------------------------------------
  // Purpose: perform MCSP tendency calculations
  //----------------------------------------------------------------------------

  if (!runtime_opt.mcsp_enabled) return;

  //----------------------------------------------------------------------------
  // initialize variables

  const bool do_mcsp_t   = (runtime_opt.mcsp_t_coeff > 0);
  const bool do_mcsp_q   = (runtime_opt.mcsp_q_coeff > 0);
  // momentum is active for any non-zero coefficient; a negative coefficient
  // flips the leading sign in the tendency, switching up-gradient forcing
  // (default) to down-gradient forcing.
  const bool do_mcsp_mom = (runtime_opt.mcsp_mom_coeff != 0);

  // Allocate temporary arrays
  uview_1d<Real> mcsp_tend_s, mcsp_tend_q, mcsp_tend_u, mcsp_tend_v;
  workspace.template take_many_contiguous_unsafe<4>(
    {"mcsp_tend_s", "mcsp_tend_q", "mcsp_tend_u", "mcsp_tend_v"},
    {&mcsp_tend_s, &mcsp_tend_q, &mcsp_tend_u, &mcsp_tend_v});

  Real zm_avg_tend_s = 0;     // mass weighted column average DSE tendency from ZM
  Real zm_avg_tend_q = 0;     // mass weighted column average qv tendency from ZM
  Real pdel_sum = 0;          // column integrated pressure thickness
  Real mcsp_avg_tend_s = 0;   // mass weighted column average MCSP tendency of DSE
  Real mcsp_avg_tend_q = 0;   // mass weighted column average MCSP tendency of qv
  Real mcsp_avg_tend_k = 0;   // mass weighted column average MCSP tendency of kinetic energy

  // Initialize arrays
  Kokkos::parallel_for(Kokkos::TeamVectorRange(team, pver), [&] (const Int& k) {
    mcsp_tend_s(k) = 0;
    mcsp_tend_q(k) = 0;
    mcsp_tend_u(k) = 0;
    mcsp_tend_v(k) = 0;
    mcsp_ds_out(k) = 0;
    mcsp_dq_out(k) = 0;
    mcsp_du_out(k) = 0;
    mcsp_dv_out(k) = 0;
  });
  team.team_barrier();

  //----------------------------------------------------------------------------
  // derive the scalar shear metric used for gating/scaling

  // The shear vector is computed by zm_conv_mcsp_calculate_shear() prior to
  // zm_conv_main() so that it can also be used to scale the evaporation
  // efficiency in zm_conv_evap().
  // The momentum forcing always follows the (u,v) shear vector (du~shear_u,
  // dv~shear_v). The mcsp_use_full_shear option only controls the scalar shear
  // used for the activation threshold and diagnostic: the full shear magnitude,
  // or the legacy signed zonal shear (which reproduces E3SMv3, since the same
  // shear also gates the T/q tendencies). The gate below uses abs(mcsp_shear),
  // which equals the magnitude either way.
  mcsp_shear = runtime_opt.calc_shear_metric(shear_u, shear_v);

  // With use_shear_scaling_mcsp the hard shear gate is replaced by a trapezoid
  // function of the shear that scales the T/q coefficients (MCSP is inactive
  // wherever the scaling is zero). Otherwise the legacy hard gate between
  // mcsp_shear_min and mcsp_shear_max is used and the coefficients are not modified.
  Real shear_scaling = 1;
  bool shear_active  = false;
  if (runtime_opt.use_shear_scaling_mcsp) {
    shear_scaling = runtime_opt.calc_mcsp_shear_scaling(mcsp_shear);
    shear_active  = (shear_scaling > 0);
  } else {
    shear_active  = (std::abs(mcsp_shear) >= runtime_opt.mcsp_shear_min &&
                     std::abs(mcsp_shear) <  runtime_opt.mcsp_shear_max);
  }
  const Real mcsp_t_coeff = shear_scaling * runtime_opt.mcsp_t_coeff;
  const Real mcsp_q_coeff = shear_scaling * runtime_opt.mcsp_q_coeff;

  //----------------------------------------------------------------------------
  // calculate mass weighted column average tendencies from ZM

  zm_depth = 0;
  if (cldtop_klev >= 0) {
    // integrate pressure and ZM tendencies over column using parallel reduction
    Kokkos::parallel_reduce(Kokkos::TeamVectorRange(team, cldtop_klev, pver),
      [&] (const Int& k, Real& tend_s_sum, Real& tend_q_sum, Real& pdel_tot) {
        tend_s_sum += ptend_zm_s(k) * state_pdel(k);
        tend_q_sum += ptend_zm_q(k) * state_pdel(k);
        pdel_tot += state_pdel(k);
      },
      zm_avg_tend_s, zm_avg_tend_q, pdel_sum);
    team.team_barrier();

    // normalize integrated ZM tendencies by total mass
    zm_avg_tend_s /= pdel_sum;
    zm_avg_tend_q /= pdel_sum;
    // calculate diagnostic zm_depth
    zm_depth = state_pint(pver) - state_pmid(cldtop_klev);
  }
  team.team_barrier();

  //----------------------------------------------------------------------------
  // Note: To conserve total energy we need to account for the kinteic energy tendency
  // which we can obtain from the velocity tendencies based on the following:
  //   KE_new = (u_new^2 + v_new^2)/2
  //          = [ (u_old+du)^2 + (v_old+dv)^2 ]/2
  //          = [ ( u_old^2 + 2*u_old*du + du^2 ) + ( v_old^2 + 2*v_old*dv + dv^2 ) ]/2
  //          = ( u_old^2 + v_old^2 )/2 + ( 2*u_old*du + du^2 + 2*v_old*dv + dv^2 )/2
  //          = KE_old + [ 2*u_old*du + du^2 + 2*v_old*dv + dv^2 ] /2

  //----------------------------------------------------------------------------
  // calculate MCSP tendencies

  // check that ZM produced tendencies over a depth that exceeds the threshold
  if (zm_depth >= ZMC::MCSP_conv_depth_min) {
    // check that ZM provided a non-zero column total heating
    if (zm_avg_tend_s > 0) {
      // check that there is sufficient wind shear to justify coherent organization
      if (shear_active) {
        // Calculate tendencies and integrate them using parallel reduce
        Kokkos::parallel_reduce(Kokkos::TeamVectorRange(team, cldtop_klev, pver),
          [&] (const Int& k, Real& avg_s, Real& avg_q, Real& avg_k) {

            // See eq 7-8 of Moncrieff et al. (2017) - also eq (5) of Moncrieff & Liu (2006)
            const Real pdepth_mid_k = state_pint(pver) - state_pmid(k);
            const Real pdepth_total = state_pint(pver) - state_pmid(cldtop_klev);

            // specify the assumed vertical structure
            if (do_mcsp_t) mcsp_tend_s(k) = -1 * mcsp_t_coeff * std::sin(2 * PC::Pi * (pdepth_mid_k / pdepth_total));
            if (do_mcsp_q) mcsp_tend_q(k) = -1 * mcsp_q_coeff * std::sin(2 * PC::Pi * (pdepth_mid_k / pdepth_total));
            // Momentum tendencies are scaled by the storm-relative shear vector so
            // mcsp_mom_coeff is a dimensionless O(0.01-0.1) fraction rather than a
            // raw acceleration. The resulting wind tendency is
            //   du/dt = -mcsp_mom_coeff * shear_u * cos(...) / MCSP_mom_tau
            // where MCSP_mom_tau is a fixed timescale (rather than the physics time
            // step) so the forcing does not depend on the model time step.
            // The leading minus sign makes the forcing up-gradient (amplifying the
            // shear), consistent with organized-convection momentum transport
            // (Moncrieff). Using the shear components keeps the tendency aligned
            // with the shear vector and bounds the KE correction.
            if (do_mcsp_mom) {
              const Real cos_struct = std::cos(PC::Pi * (pdepth_mid_k / pdepth_total));
              mcsp_tend_u(k) = -1 * runtime_opt.mcsp_mom_coeff * shear_u * cos_struct / ZMC::MCSP_mom_tau;
              mcsp_tend_v(k) = -1 * runtime_opt.mcsp_mom_coeff * shear_v * cos_struct / ZMC::MCSP_mom_tau;
            }

            // scale the vertical structure by the ZM heating/drying tendencies
            if (do_mcsp_t) mcsp_tend_s(k) = zm_avg_tend_s * mcsp_tend_s(k);
            if (do_mcsp_q) mcsp_tend_q(k) = zm_avg_tend_q * mcsp_tend_q(k);

            // integrate the DSE/qv tendencies for energy/mass fixer
            if (do_mcsp_t) avg_s += mcsp_tend_s(k) * state_pdel(k) / pdel_sum;
            if (do_mcsp_q) avg_q += mcsp_tend_q(k) * state_pdel(k) / pdel_sum;

            // integrate the change in kinetic energy (KE) for energy fixer
            if (do_mcsp_mom) {
              const Real tend_k = (2 * mcsp_tend_u(k) * ztodt * state_u(k) + mcsp_tend_u(k) * mcsp_tend_u(k) * ztodt * ztodt
                                  +2 * mcsp_tend_v(k) * ztodt * state_v(k) + mcsp_tend_v(k) * mcsp_tend_v(k) * ztodt * ztodt) / 2 / ztodt;
              avg_k += tend_k * state_pdel(k) / pdel_sum;
            }
          },
          mcsp_avg_tend_s, mcsp_avg_tend_q, mcsp_avg_tend_k);
        team.team_barrier();
      } // shear threshold
    } // zm_avg_tend_s > 0
  } // zm_depth >= MCSP_conv_depth_min

  //----------------------------------------------------------------------------
  // subtract the mass weighted average qv tendency for mass conservation

  const Int k_start = Kokkos::max(cldtop_klev, 0);
  Kokkos::parallel_for(Kokkos::TeamVectorRange(team, k_start, pver), [&] (const Int& k) {
    mcsp_dq_out(k) = mcsp_tend_q(k) - mcsp_avg_tend_q;
  });
  team.team_barrier();

  //----------------------------------------------------------------------------
  // limit MCSP drying to the vapor available after the ZM tendency

  // The MCSP qv tendency scales with the column-mean ZM drying rather than the
  // local vapor, so near cloud top it can remove more vapor than the layer
  // holds. Cap the drying in each layer at the vapor above MCSP_q_floor, and
  // take the removed drying out of the moistening, layer by layer in
  // proportion, so the column integral stays zero. Scaling down the
  // moistening cannot create a new violation, and the deficit cannot exceed
  // the moistening because the unlimited profile integrates to zero. Columns
  // where no layer hits the cap are unchanged (BFB).
  if (do_mcsp_q) {
    Real deficit = 0; // mass weighted drying removed by the cap
    Real moist   = 0; // mass weighted MCSP moistening
    Kokkos::parallel_reduce(Kokkos::TeamVectorRange(team, k_start, pver),
      [&] (const Int& k, Real& def_sum, Real& moist_sum) {
        const Real avail = Kokkos::max(state_q(k) + ztodt*ptend_zm_q(k) - ZMC::MCSP_q_floor, Real(0)) / ztodt;
        if (mcsp_dq_out(k) < -avail) {
          def_sum += (-avail - mcsp_dq_out(k)) * state_pdel(k);
          mcsp_dq_out(k) = -avail;
        } else if (mcsp_dq_out(k) > 0) {
          moist_sum += mcsp_dq_out(k) * state_pdel(k);
        }
      },
      deficit, moist);
    team.team_barrier();

    if (deficit > 0 && moist > 0) {
      const Real moist_fac = Kokkos::max(Kokkos::min((moist - deficit) / moist, Real(1)), Real(0));
      Kokkos::parallel_for(Kokkos::TeamVectorRange(team, k_start, pver), [&] (const Int& k) {
        if (mcsp_dq_out(k) > 0) mcsp_dq_out(k) *= moist_fac;
      });
      team.team_barrier();
    }
  }

  //----------------------------------------------------------------------------
  // calculate final output tendencies

  mcsp_freq = 0;
  bool any_tend = false;

  // Calculate final tendencies and check frequency in a single parallel_reduce.
  // The loop start is clamped (k_start) so inactive columns (cldtop_klev == -1
  // sentinel) do not form a negative range; all MCSP tendencies are zero there.
  Kokkos::parallel_reduce(Kokkos::TeamVectorRange(team, k_start, pver),
    [&] (const Int& k, bool& local_freq) {
      // subtract mass weighted average tendencies for energy conservation
      // (mcsp_dq_out was set and limited above)
      mcsp_ds_out(k) = mcsp_tend_s(k) - mcsp_avg_tend_s;
      mcsp_du_out(k) = mcsp_tend_u(k);
      mcsp_dv_out(k) = mcsp_tend_v(k);

      // make sure kinetic energy correction is added to DSE tendency
      // to conserve total energy whenever momentum tendencies are calculated
      if (do_mcsp_mom) {
        mcsp_ds_out(k) = mcsp_ds_out(k) - mcsp_avg_tend_k;
      }

      // update output tendencies
      if (do_mcsp_t)   ptend_s(k) = ptend_s(k) + mcsp_ds_out(k);
      if (do_mcsp_q)   ptend_q(k) = ptend_q(k) + mcsp_dq_out(k);
      if (do_mcsp_mom) ptend_u(k) = ptend_u(k) + mcsp_du_out(k);
      if (do_mcsp_mom) ptend_v(k) = ptend_v(k) + mcsp_dv_out(k);

      // adjust units for diagnostic outputs
      if (do_mcsp_t) mcsp_ds_out(k) = mcsp_ds_out(k) / PC::Cpair.value;

      // update frequency if MCSP contributes any tendency in the column
      if (std::abs(mcsp_tend_s(k)) > 0 || std::abs(mcsp_tend_q(k)) > 0 ||
          std::abs(mcsp_tend_u(k)) > 0 || std::abs(mcsp_tend_v(k)) > 0) {
        local_freq = true;
      }
    },
    Kokkos::LOr<bool>(any_tend));
  team.team_barrier();

  if (any_tend) mcsp_freq = 1;

  workspace.template release_many_contiguous<4>(
    {&mcsp_tend_s, &mcsp_tend_q, &mcsp_tend_u, &mcsp_tend_v});
}

} // namespace zm
} // namespace scream

#endif
