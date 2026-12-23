#ifndef ZM_ZM_CLOUD_PROPERTIES_IMPL_HPP
#define ZM_ZM_CLOUD_PROPERTIES_IMPL_HPP

#include "zm_functions.hpp" // for ETI only but harmless for GPU

namespace scream {
namespace zm {

/*
 * Implementation of zm zm_cloud_properties. Clients should NOT
 * #include this file, but include zm_functions.hpp instead.
 */

template<typename S, typename D>
KOKKOS_FUNCTION
void Functions<S,D>::zm_cloud_properties(
  // Inputs
  const MemberType& team,
  const Workspace& workspace,
  const ZmRuntimeOpt& runtime_opt,
  const Int& pver, // number of mid-point vertical levels
  const Int& pverp, // number of interface vertical levels
  const Int& msg, // number of levels to ignore at model top
  const Int& limcnv, // convection limiting level
  const uview_1d<const Real>& p_mid, // env pressure at mid-point
  const uview_1d<const Real>& z_mid, // env altitude at mid-point
  const uview_1d<const Real>& z_int, // env altitude at interface
  const uview_1d<const Real>& t_mid, // env temperature
  const uview_1d<const Real>& s_mid, // env dry static energy of env [K] (normalized)
  const uview_1d<const Real>& s_int, // interface values of dry stat energy
  const uview_1d<const Real>& q_mid, // env specific humidity
  const Real& landfrac, // Land fraction
  const Real& c0_rh_fac, // c0 humidity scaling factor (one if disabled)
  const Real& tpert_g, // PBL temperature perturbation
  const Int& jb, // updraft base level
  const Int& lel, // updraft parcel launch level
  // Outputs
  Int& cldtop_klev, // updraft plume top
  Int& jlcl, // updraft lifting cond level
  Int& j0, // level where detrainment begins (starting at h_env_min)
  Int& jd, // level of downdraft
  const uview_1d<Real>& mflx_up, // updraft mass flux
  const uview_1d<Real>& entr_up, // entrainment rate of updraft
  const uview_1d<Real>& detr_up, // detrainement rate of updraft
  const uview_1d<Real>& mflx_dn, // downdraft mass flux
  const uview_1d<Real>& entr_dn, // downdraft entrainment rate
  const uview_1d<Real>& mflx_net, // net mass flux
  const uview_1d<Real>& s_upd, // updraft dry static energy [K] (normalized)
  const uview_1d<Real>& q_upd, // updraft specific humidity [kg/kg]
  const uview_1d<Real>& ql, // updraft liq water
  const uview_1d<Real>& s_dnd, // dndraft dry static energy [K] (normalized)
  const uview_1d<Real>& q_dnd, // dndraft specific humidity [kg/kg]
  const uview_1d<Real>& qst, // env saturation mixing ratio
  const uview_1d<Real>& cu, // condensation rate
  const uview_1d<Real>& evp, // evaporation rate
  const uview_1d<Real>& pflx, // precipitation flux thru layer (pverp-sized)
  const uview_1d<Real>& rprd) // rate of production of precip at that layer
{
  // Physics constants (local aliases for readability)
  const Real latvap = PC::LatVap.value;
  const Real cpair  = PC::Cpair.value;
  const Real grav   = PC::gravit.value;
  const Real epsilo = PC::ep_2.value;
  const Real rdair  = PC::Rair.value;

  // Minimum updraft mass flux below which the layer is considered inactive
  // If updraft MSE undershoots saturated MSE by more than this, cloud top is 1 level up

  // =========================================================================
  // Allocate temporary workspace arrays (all pver-sized; pflxs used as pverp)
  // =========================================================================
  // detr_turb holds the turbulent part of detr_up (see step 6b)
  uview_1d<Real> gamma, dz, h_env, h_env_sat, h_upd, h_dnd, qsthat, hsthat,
                 gamhat, q_dnd_sat, lambda, fice, tug, tmp_frz, pflxs, detr_turb;
  workspace.template take_many_contiguous_unsafe<16>(
    {"gamma", "dz", "h_env", "h_env_sat", "h_upd", "h_dnd", "qsthat", "hsthat",
     "gamhat", "q_dnd_sat", "lambda", "fice", "tug", "tmp_frz", "pflxs", "detr_turb"},
    {&gamma, &dz, &h_env, &h_env_sat, &h_upd, &h_dnd, &qsthat, &hsthat,
     &gamhat, &q_dnd_sat, &lambda, &fice, &tug, &tmp_frz, &pflxs, &detr_turb});

  // Scalar locals (captured by reference in Kokkos lambdas)
  Real c0mask = 0, totpcp = 0, totevp = 0, h_env_min = 1.e6, lambda_max = 0, tot_frz = 0;
  Int  khighest = 0, klowest = 0;
  j0 = msg;

  // Land/ocean blend of autoconversion coefficient
  c0mask = runtime_opt.c0_ocn * (1 - landfrac) + runtime_opt.c0_lnd * landfrac;

  // =========================================================================
  // 1. Initialize 2D variables (each k independent)
  // =========================================================================
  Kokkos::parallel_for(Kokkos::TeamVectorRange(team, pver), [&] (const Int& k) {
    // Saturation specific humidity at mid-level
    Real est, qs_val;
    qsat_hPa(t_mid(k), p_mid(k), est, qs_val);
    qst(k) = qs_val;

    // Lapse rate parameter gamma = (Lv/Cp) * d(qsat)/dT  - see eq (4.118)
    gamma(k) = qst(k) * (1 + qst(k)/epsilo) * epsilo *
               latvap / (rdair * t_mid(k)*t_mid(k)) * latvap / cpair;

    // Layer thickness [m]
    dz(k) = z_int(k) - z_int(k+1);

    // Environmental moist static energy
    h_env(k)     = cpair*t_mid(k) + grav*z_mid(k) + latvap*q_mid(k);
    h_env_sat(k) = cpair*t_mid(k) + grav*z_mid(k) + latvap*qst(k);

    // Initialize updraft/downdraft quantities to environment values
    h_upd(k)     = h_env(k);
    h_dnd(k)     = h_env(k);
    s_upd(k)     = s_mid(k);
    s_dnd(k)     = s_mid(k);
    q_upd(k)     = q_mid(k);
    q_dnd(k)     = q_mid(k);
    q_dnd_sat(k) = q_mid(k);

    // Zero mass fluxes and tendency arrays
    mflx_up(k) = 0;  entr_up(k) = 0;  detr_up(k) = 0;
    mflx_dn(k) = 0;  entr_dn(k) = 0;  mflx_net(k) = 0;
    cu(k)      = 0;  evp(k)     = 0;
    ql(k)      = 0;  rprd(k)    = 0;
    pflx(k)    = 0;

    // Zero microphysics and workspace arrays
    lambda(k)  = 0;  fice(k)    = 0;
    tug(k)     = 0;  tmp_frz(k) = 0;
    pflxs(k)   = 0;  detr_turb(k) = 0;
  });
  team.team_barrier();

  // =========================================================================
  // 2. Interpolate thermodynamic quantities to interfaces (each k independent)
  //    Geometric mean interpolation - see eq (4.109), (4.118), (4.119)
  // =========================================================================
  Kokkos::parallel_for(Kokkos::TeamVectorRange(team, msg, pver), [&] (const Int& k) {
    // Default: use mid-level values at and above msg
    hsthat(k) = h_env_sat(k);
    qsthat(k) = qst(k);
    gamhat(k) = gamma(k);

    if (k > msg) {
      // Geometric mean interpolation for qst - see eq (4.109)
      if (std::abs(qst(k-1) - qst(k)) > ZMC::interp_diff_min) {
        qsthat(k) = std::log(qst(k-1)/qst(k)) * qst(k-1)*qst(k) / (qst(k-1) - qst(k));
      } else {
        qsthat(k) = qst(k);
      }
      // Interface saturated moist static energy
      hsthat(k) = cpair*s_int(k) + latvap*qsthat(k);

      // Geometric mean interpolation for gamma - see eq (4.118)
      if (std::abs(gamma(k-1) - gamma(k)) > ZMC::interp_diff_min) {
        gamhat(k) = std::log(gamma(k-1)/gamma(k)) * gamma(k-1)*gamma(k) / (gamma(k-1) - gamma(k));
      } else {
        gamhat(k) = gamma(k);
      }
    }
  });
  team.team_barrier();

  // =========================================================================
  // 3. Initialize cldtop_klev, jd, jlcl; find j0 (level of min saturated MSE)
  // =========================================================================
  // Initial cloud top estimate: at least one level below the convection limit
  Kokkos::single(Kokkos::PerTeam(team), [&] () {
    cldtop_klev   = Kokkos::max(lel, limcnv + 1);
    cldtop_klev   = Kokkos::min(cldtop_klev,  pver - 1);
    jd   = pver - 1;
    jlcl = lel;
  });
  team.team_barrier();

  // Find level of minimum h_env_sat between cldtop_klev and jb (detrainment onset level)
  using ValLocType = Kokkos::ValLocScalar<Real, Int>;
  ValLocType j0_result;
  const Int range_start = Kokkos::max(msg, cldtop_klev);
  Kokkos::parallel_reduce(Kokkos::TeamVectorRange(team, range_start, jb + 1),
    [&] (const Int& k, ValLocType& local) {
      if (h_env_sat(k) < local.val) {
        local.val = h_env_sat(k);
        local.loc = k;
      }
    },
    Kokkos::MinLoc<Real, Int>(j0_result));
  team.team_barrier();

  Kokkos::single(Kokkos::PerTeam(team), [&] () {
    if (j0_result.val < h_env_min) {
      j0 = j0_result.loc;
    }
    // Constrain j0 to a physically valid detrainment range
    j0 = Kokkos::min(j0, jb - 2);
    j0 = Kokkos::max(j0, cldtop_klev + 2);
    j0 = Kokkos::min(j0, pver - 1);
  });

  if (j0_result.val < h_env_min) {
    h_env_min = j0_result.val;
  }
  team.team_barrier();

  // =========================================================================
  // 4. Initialize updraft MSE with PBL temperature perturbation (each k independent)
  // =========================================================================
  Kokkos::parallel_for(Kokkos::TeamVectorRange(team, msg, pver), [&] (const Int& k) {
    if (k >= cldtop_klev && k <= jb) {
      if (runtime_opt.tpert_fix) {
        // No PBL perturbation applied (tpert_fix disables it)
        h_upd(k) = h_env(jb) + cpair * runtime_opt.tiedke_add;
        s_upd(k) = s_mid(jb) + runtime_opt.tiedke_add;
      } else {
        h_upd(k) = h_env(jb) + cpair * (runtime_opt.tiedke_add + runtime_opt.tpert_fac * tpert_g);
        s_upd(k) = s_mid(jb) + runtime_opt.tiedke_add + runtime_opt.tpert_fac * tpert_g;
      }
    }
  });
  team.team_barrier();

  // =========================================================================
  // 5. Compute fractional entrainment rate profile
  // =========================================================================
  zm_calc_fractional_entrainment(team, workspace, pver, pverp, msg, jb, cldtop_klev, j0,
                                  z_mid, z_int, dz, h_env, h_env_sat,
                                  h_env_min, lambda, lambda_max);
  team.team_barrier();

  // =========================================================================
  // ITERATION (itnum = 1 in Fortran: no outer loop needed)
  // =========================================================================

  // 6a. Zero condensation and liquid water arrays (each k independent)
  Kokkos::parallel_for(Kokkos::TeamVectorRange(team, pver), [&] (const Int& k) {
    cu(k) = 0;
    ql(k) = 0;
  });
  team.team_barrier();

  // =========================================================================
  // 6b. Compute updraft mass flux profile from cloud base upward
  //     (serial: entr_up(k) depends on mflx_up(k+1) from previous iteration)
  // =========================================================================
  Kokkos::single(Kokkos::PerTeam(team), [&] () {
    if (lambda_max > 0) {
      // Cloud base: unit mass flux, all entrainment
      mflx_up(jb) = 1;
      entr_up(jb) = mflx_up(jb) / dz(jb);

      // Turbulent entrainment/detrainment (frac_turb_entr/frac_turb_detr) is
      // added on top of the dynamic (lambda) profile. When the two differ the
      // net turbulent exchange changes the mass flux, which is tracked as a
      // running factor turb_fac = mflx_up/mflx_dyn applied from cloud base up.
      // With both rates zero, turb_fac stays exactly 1 and the added rates are
      // exactly 0, so every expression below reduces to the original one (BFB).
      Real turb_fac  = 1;            // turb_fac at the interface below level k
      Real mflx_dyn_below = mflx_up(jb); // dynamic mass flux at the interface below level k

      // Integrate upward using the fractional entrainment lambda profile
      for (Int k = pver - 1; k >= msg; --k) {
        if (k >= cldtop_klev && k < jb) {
          // Height above cloud base interface
          const Real zuef = z_int(k) - z_int(jb);
          // Mass flux at top of layer (interface between k and k+1)
          const Real rmue  = (1/lambda_max) * (std::exp(lambda(k+1)*zuef) - 1) / zuef;
          // Dynamic mass flux at bottom of layer
          const Real mflx_dyn = (1/lambda_max) * (std::exp(lambda(k)*zuef) - 1) / zuef;
          // Separate the mixing into a dynamic part tied to the mass flux
          // gradient (the lambda profile above) and an always-present
          // turbulent part, similar to:
          // De Rooy, W. C., & Siebesma, A. P. (2010). Analytic expressions for entrainment
          //   and detrainment in cumulus convection. Quart. J. Roy. Meteor. Soc., 136 , 1216-1227.
          // The dynamic rates are scaled by turb_fac so they act on the
          // actual (turbulence-modified) mass flux.
          const Real entr_dyn = turb_fac * (rmue - mflx_dyn_below) / dz(k);
          const Real detr_dyn = turb_fac * (rmue - mflx_dyn)       / dz(k);
          const Real mflx_ref = turb_fac * mflx_dyn;
          const Real entr_add = Kokkos::max(Real(0), runtime_opt.frac_turb_entr * mflx_ref);
          // Cap the turbulent detrainment so the total detrainment over the
          // layer cannot exceed the mass flux entering from below
          // (mflx_up(k+1)). Without this bound the explicit liquid-water
          // detrainment term in the condensate budget (step 6j:
          // dz*detr_up*ql) could remove more liquid than the layer receives
          // and drive condensate and rain production negative. It also keeps
          // the mass flux nonnegative.
          const Real detr_add = Kokkos::min(
            Kokkos::max(Real(0), runtime_opt.frac_turb_detr * mflx_ref),
            Kokkos::max(Real(0), mflx_up(k+1)/dz(k) - detr_dyn));
          entr_up(k) = entr_dyn + entr_add;
          detr_up(k) = detr_dyn + detr_add;
          // Mass flux at bottom of layer, consistent with
          // (entr_up-detr_up)*dz = mflx_up(k)-mflx_up(k+1)
          mflx_up(k) = mflx_ref + dz(k)*(entr_add - detr_add);
          // Keep the turbulent detrainment separately. Unlike the dynamic
          // detrainment (plumes ending at neutral buoyancy, which leave with
          // saturated environmental properties), turbulent exchange removes
          // bulk updraft air, so the updraft budgets below export updraft
          // properties for it.
          detr_turb(k) = detr_add;
          // Update running factors for the next level up
          if (mflx_dyn > 0) turb_fac = mflx_up(k) / mflx_dyn;
          mflx_dyn_below = mflx_dyn;
        }
      }
    }
  });
  team.team_barrier();

  // =========================================================================
  // 6c. Update updraft MSE profile from cloud base upward
  //     (serial: h_upd(k) depends on h_upd(k+1) from previous iteration)
  // =========================================================================
  khighest = lel;
  klowest  = jb;
  Kokkos::single(Kokkos::PerTeam(team), [&] () {
    for (Int k = klowest - 1; k >= khighest; --k) {
      if (k <= jb - 1 && k >= lel && lambda_max > 0) {
        if (mflx_up(k) < ZMC::mu_min) {
          // Below threshold: detrain all upward flux, reset to environment
          h_upd(k)   = h_env(k);
          mflx_up(k) = 0;
          entr_up(k) = 0;
          detr_up(k) = mflx_up(k+1) / dz(k);
          detr_turb(k) = 0;
        } else if (detr_turb(k) > 0) {
          // MSE budget with turbulent exchange: the dynamic detrainment leaves
          // with saturated environmental MSE, while the turbulent detrainment
          // exports the updraft's own MSE. That term is treated implicitly
          // (moved to the left-hand side), which makes the turbulent part a
          // relaxation of h_upd toward h_env that stays bounded for any dz*detr_turb.
          const Real detr_dyn = detr_up(k) - detr_turb(k);
          h_upd(k) = (mflx_up(k+1)*h_upd(k+1)
                      + dz(k)*(entr_up(k)*h_env(k) - detr_dyn*h_env_sat(k)))
                   / (mflx_up(k) + dz(k)*detr_turb(k));
        } else {
          // MSE budget: updraft MSE is flux-weighted mix of below and environment
          h_upd(k) = mflx_up(k+1)/mflx_up(k) * h_upd(k+1)
                   + dz(k)/mflx_up(k) * (entr_up(k)*h_env(k) - detr_up(k)*h_env_sat(k));
        }
      }
    }
  });
  team.team_barrier();

  // =========================================================================
  // 6d. Accumulate freezing contribution for cloud top determination
  //     (tmp_frz currently zero; parallel reduce for future microphysics)
  // =========================================================================
  Kokkos::parallel_reduce(Kokkos::TeamVectorRange(team, pver),
                           [&] (const Int& k, Real& val) {
                             val += tmp_frz(k) * dz(k);
                           }, tot_frz);
  team.team_barrier();

  // =========================================================================
  // 6e. Determine cloud top by comparing updraft and saturated env MSE
  //     (serial: doit flag creates sequential dependency)
  // =========================================================================
  Kokkos::single(Kokkos::PerTeam(team), [&] () {
    bool doit = true;
    for (Int k = klowest - 2; k >= khighest - 1; --k) {
      if (doit && k <= jb - 2 && k >= lel - 1) {
        if (h_upd(k) <= hsthat(k) && h_upd(k+1) > hsthat(k+1)
            && mflx_up(k) >= ZMC::mu_min) {
          // Updraft MSE crosses saturation MSE from above: this is the cloud top
          if (h_upd(k) - hsthat(k) < ZMC::hu_diff_min) {
            cldtop_klev = k + 1;  // Large undershoot: cloud top is one level higher
          } else {
            cldtop_klev = k;
          }
          doit = false;
        } else if ((h_upd(k) > h_upd(jb) && tot_frz <= 0)
                   || mflx_up(k) < ZMC::mu_min) {
          // Neutral or negative buoyancy, or sub-threshold mass flux
          cldtop_klev   = k + 1;
          doit = false;
        }
      }
    }
  });
  team.team_barrier();

  // =========================================================================
  // 6f. Zero mass fluxes at and above updated cloud top (each k independent)
  // =========================================================================
  Kokkos::parallel_for(Kokkos::TeamVectorRange(team, msg, pver), [&] (const Int& k) {
    if (lambda_max > 0) {
      // Zero all updraft quantities at and above cloud top
      if (k >= lel && k <= cldtop_klev) {
        mflx_up(k) = 0;
        entr_up(k) = 0;
        detr_up(k) = 0;
        detr_turb(k) = 0;
        h_upd(k)   = h_env(k);
      }
      // At the cloud top level: non-zero detrainment to conserve mass
      if (k == cldtop_klev) {
        detr_up(k) = mflx_up(k+1) / dz(k);
        entr_up(k) = 0;
        mflx_up(k) = 0;
      }
    }
  });
  team.team_barrier();

  // =========================================================================
  // 6g. LCL determination: compute s_upd, q_upd from cloud base upward and
  //     find the level where the updraft first reaches saturation
  //     (serial: done flag and upward mass-balance chain)
  // =========================================================================
  Kokkos::single(Kokkos::PerTeam(team), [&] () {
    bool done = false;
    for (Int k = pver - 1; k >= msg + 1; --k) {
      // Initialize s_upd, q_upd at cloud base from h_upd
      if (k == jb && lambda_max > 0) {
        q_upd(k) = q_mid(jb);
        s_upd(k) = (h_upd(k) - latvap * q_upd(k)) / cpair;
      }
      // Compute updraft thermodynamics above cloud base up to cloud top
      if (!done && k > cldtop_klev && k < jb && lambda_max > 0) {
        if (detr_turb(k) > 0) {
          // Same split as the MSE budget in 6c: dynamic detrainment leaves
          // with s_mid and qst, turbulent detrainment exports the updraft's
          // own s_upd and q_upd (implicit, consistent with h_upd).
          const Real detr_dyn = detr_up(k) - detr_turb(k);
          const Real denom    = mflx_up(k) + dz(k)*detr_turb(k);
          s_upd(k) = (mflx_up(k+1)*s_upd(k+1)
                      + dz(k)*(entr_up(k) - detr_dyn)*s_mid(k)) / denom;
          q_upd(k) = (mflx_up(k+1)*q_upd(k+1)
                      + dz(k)*(entr_up(k)*q_mid(k) - detr_dyn*qst(k))) / denom;
        } else {
          s_upd(k) = mflx_up(k+1)/mflx_up(k) * s_upd(k+1)
                   + dz(k)/mflx_up(k) * (entr_up(k) - detr_up(k)) * s_mid(k);
          q_upd(k) = mflx_up(k+1)/mflx_up(k) * q_upd(k+1)
                   + dz(k)/mflx_up(k) * (entr_up(k)*q_mid(k) - detr_up(k)*qst(k));
        }

        // Updraft temperature at the layer interface
        const Real tu    = s_upd(k) - grav/cpair * z_int(k);
        // Saturation check at interface pressure (average of adjacent mid-levels)
        const Real p_ifc = (p_mid(k) + p_mid(k-1)) / 2;
        Real estu, qstu;
        qsat_hPa(tu, p_ifc, estu, qstu);

        // LCL is the highest level where updraft is just saturated on ascent
        if (q_upd(k) >= qstu) {
          jlcl = k;
          done = true;  // Fortran equivalent: goto 690
        }
      }
    }
  });
  team.team_barrier();

  // =========================================================================
  // 6h. Above LCL: compute s_upd/q_upd from MSE and interface saturation
  //     (each k independent given cldtop_klev and jlcl are known)
  // =========================================================================
  Kokkos::parallel_for(Kokkos::TeamVectorRange(team, msg + 1, pver), [&] (const Int& k) {
    if (k > cldtop_klev && k <= jlcl && lambda_max > 0) {
      // Saturated updraft: s and q follow from MSE and saturation constraint
      s_upd(k) = s_int(k)  + (h_upd(k) - hsthat(k)) / (cpair  * (1 + gamhat(k)));
      q_upd(k) = qsthat(k) + gamhat(k) * (h_upd(k) - hsthat(k)) / (latvap * (1 + gamhat(k)));
    }
  });
  team.team_barrier();

  // =========================================================================
  // 6i. Condensation rate from DSE budget (each k independent given mflx_up)
  // =========================================================================
  Kokkos::parallel_for(Kokkos::TeamVectorRange(team, msg + 1, pver), [&] (const Int& k) {
    if (lambda_max > 0 && k >= cldtop_klev && k < jb) {
      // Condensation = latent heat release implied by DSE flux divergence
      cu(k) = ((mflx_up(k)*s_upd(k) - mflx_up(k+1)*s_upd(k+1))/dz(k)
               - (entr_up(k) - detr_up(k))*s_mid(k))
              / (latvap/cpair);
      // The dynamic detrainment leaves with s_mid (folded into the (E-D)*s_mid
      // term), while turbulent detrainment exports s_upd, so the difference
      // detr_turb*(s_upd-s_mid) must also be supplied by condensation. This is
      // kept as a separate guarded update (rather than folded into the
      // expression above) so that zero turbulent mixing stays BFB with compilers
      // that contract the original expression into FMAs.
      if (detr_turb(k) > 0) {
        cu(k) += detr_turb(k)*(s_upd(k) - s_mid(k)) / (latvap/cpair);
      }
      if (k == cldtop_klev) cu(k) = 0;                           // No condensation at cloud top
      cu(k) = Kokkos::max(Real(0), cu(k));           // Condensation must be non-negative
    }
  });
  team.team_barrier();

  // =========================================================================
  // 6j. Liquid water budget, rain production, total precipitation
  //     (serial: ql(k) depends on ql(k+1) from level below)
  // =========================================================================
  Kokkos::single(Kokkos::PerTeam(team), [&] (Real& val) {
    Real return_val = 0;
    for (Int k = pver - 1; k >= msg + 1; --k) {
      rprd(k) = 0;
      if (k >= cldtop_klev && k < jb && lambda_max > 0 && mflx_up(k) >= 0) {
        // Per-level autoconversion coefficient, optionally scaled by column
        // humidity and environmental temperature. The same value must be used
        // for the ql sink and rain production so that the liquid budget closes.
        // Identical to c0mask when both scalings are disabled.
        const Real c0_k = runtime_opt.calc_c0(c0mask, c0_rh_fac, t_mid(k));
        if (mflx_up(k) > 0) {
          // Liquid water mass budget (without autoconversion sink)
          const Real ql1 = (mflx_up(k+1)*ql(k+1)
                            - dz(k)*detr_up(k)*ql(k+1)
                            + dz(k)*cu(k)) / mflx_up(k);
          // Apply autoconversion sink (c0_k * dz)
          ql(k) = ql1 / (1 + dz(k)*c0_k);
        } else {
          ql(k) = 0;
        }
        // Net column precipitation = condensation minus detrained liquid
        return_val += dz(k) * (cu(k) - detr_up(k)*ql(k+1));
        // Rain production rate by autoconversion
        rprd(k) = c0_k * mflx_up(k) * ql(k);
      }
    }
    val = return_val;
  }, totpcp);
  team.team_barrier();

  // =========================================================================
  // 7. Downdraft properties
  // =========================================================================
  zm_downdraft_properties(team, runtime_opt, pver, pverp, msg, jb, cldtop_klev, j0, jd,
                           z_int, dz, s_mid, q_mid, h_env,
                           lambda, lambda_max,
                           qsthat, hsthat, gamhat,
                           rprd, mflx_up,
                           mflx_dn, entr_dn, s_dnd, q_dnd, h_dnd,
                           q_dnd_sat, evp, totevp);
  team.team_barrier();

  // =========================================================================
  // 8. Scale downdraft by precipitation availability - see eq (4.106)
  // =========================================================================
  totpcp = Kokkos::max(Real(0), totpcp);
  totevp = Kokkos::max(Real(0), totevp);

  Kokkos::parallel_for(Kokkos::TeamVectorRange(team, msg + 1, pver), [&] (const Int& k) {
    if (totevp > 0 && totpcp > 0) {
      // ZM95 eq. 11 / CAM3 TN-464 eq. 4.40: alpha = mu*P/(P + EVP), with EVP the
      // evaporation per unit alpha, so downdraft evaporation stays below mu*P.
      // mflx_dn already carries mu (= alfa), so totevp = alfa*EVP and the scale
      // that turns alfa into alpha is P/(P + totevp/alfa).
      const Real scale = Kokkos::min(Real(1), totpcp / (totpcp + totevp / runtime_opt.alfa));
      mflx_dn(k) *= scale;
      entr_dn(k) *= scale;
      evp(k)     *= scale;
    } else {
      mflx_dn(k) = 0;
      entr_dn(k) = 0;
      evp(k)     = 0;
    }
    // Net precipitation production after evaporation
    rprd(k) = rprd(k) - evp(k);
  });
  team.team_barrier();

  // =========================================================================
  // 9. Cumulative precipitation flux at interfaces (serial: running sum)
  // =========================================================================
  Kokkos::single(Kokkos::PerTeam(team), [&] () {
    pflx(0) = 0;
    for (Int k = 1; k <= pver; ++k) {
      pflx(k) = pflx(k-1) + rprd(k-1) * dz(k-1);
    }
  });
  team.team_barrier();

  // =========================================================================
  // 10. Net mass flux (each k independent)
  // =========================================================================
  Kokkos::parallel_for(Kokkos::TeamVectorRange(team, msg, pver), [&] (const Int& k) {
    mflx_net(k) = mflx_up(k) + mflx_dn(k);
  });
  team.team_barrier();

  // Release workspace
  workspace.template release_many_contiguous<16>(
    {&gamma, &dz, &h_env, &h_env_sat, &h_upd, &h_dnd, &qsthat, &hsthat,
     &gamhat, &q_dnd_sat, &lambda, &fice, &tug, &tmp_frz, &pflxs, &detr_turb});
}

} // namespace zm
} // namespace scream

#endif
