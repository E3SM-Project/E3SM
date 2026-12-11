#ifndef ZM_ZM_OPTS_IMPL_HPP
#define ZM_ZM_OPTS_IMPL_HPP

#include "zm_functions.hpp" // for ETI only but harmless for GPU

namespace scream {
namespace zm {

/*
 * Implementation of zm zm_opts_init. Clients should NOT
 * #include this file, but include zm_functions.hpp instead.
 */

template<typename S, typename D>
void Functions<S,D>::zm_opts_init()
{
  s_zm_opts.apply_detr_tend     = true;
  s_zm_opts.upper_limit_pref    = 40e2;
  s_zm_opts.plenest             = static_cast<Int>(ZMC::tmax-ZMC::tmin) + 3;
  s_zm_opts.tau                 = 3600;
  s_zm_opts.alfa                = ZMC::alfa;
  s_zm_opts.evap_efficiency_min = ZMC::evap_efficiency_min;
  s_zm_opts.evap_efficiency_max = ZMC::evap_efficiency_max;
  s_zm_opts.dmpdz               = ZMC::dmpdz;
  s_zm_opts.frac_turb_entr      = 0;
  s_zm_opts.frac_turb_detr      = 0;
  s_zm_opts.tpert_fix           = true;
  s_zm_opts.tpert_fac           = 2;
  s_zm_opts.tiedke_add          = ZMC::tiedke_add;
  s_zm_opts.c0_lnd              = ZMC::c0;
  s_zm_opts.c0_ocn              = ZMC::c0;
  s_zm_opts.num_cin             = 1;
  s_zm_opts.limcnv              = 23; // note - default for E3SMv3 => ne30pg2 w/ L80
  s_zm_opts.mx_bot_lyr_adj      = 1;
  s_zm_opts.trig_dcape          = true;
  s_zm_opts.trig_ull            = true;
  s_zm_opts.clos_dyn_adj        = true;
  s_zm_opts.no_deep_pbl         = false;
  s_zm_opts.cape_threshold      = ZMC::cape_threshold;
  s_zm_opts.dcape_threshold     = ZMC::dcape_threshold;
  // ZM micro parameters
  s_zm_opts.zm_microp           = false;
  s_zm_opts.old_snow            = true;
  // MCSP parameters
  s_zm_opts.mcsp_enabled        = true;
  s_zm_opts.mcsp_t_coeff        = ZMC::MCSP_t_coeff_default;
  s_zm_opts.mcsp_q_coeff        = ZMC::MCSP_q_coeff_default;
  // Use a negative momentum coefficient so the unit tests exercise the
  // do_mcsp_mom path AND confirm the guards admit a negative coefficient
  // (down-gradient forcing). Must match the Fortran zm_param_set_for_testing
  // setup. (This routine is only used by the standalone test harness; the real
  // eamxx run overwrites s_zm_opts via load_runtime_options from XML.)
  s_zm_opts.mcsp_mom_coeff      = -0.05;
  s_zm_opts.mcsp_use_full_shear = true;
  // shear scaling parameters (disabled to match the legacy baselines)
  s_zm_opts.use_shear_scaling_mcsp = false;
  s_zm_opts.use_shear_scaling_evap = false;
  s_zm_opts.mcsp_shear_min         = ZMC::MCSP_shear_min_default;
  s_zm_opts.mcsp_shear_optimal_min = ZMC::MCSP_shear_optimal_min_default;
  s_zm_opts.mcsp_shear_optimal_max = ZMC::MCSP_shear_optimal_max_default;
  s_zm_opts.mcsp_shear_max         = ZMC::MCSP_shear_max_default;
  s_zm_opts.evap_shear_min         = ZMC::evap_shear_min_default;
  s_zm_opts.evap_shear_max         = ZMC::evap_shear_max_default;
  // autoconversion (c0) scaling parameters (disabled to match the legacy baselines)
  s_zm_opts.use_rh_scaling_c0   = false;
  s_zm_opts.use_temp_scaling_c0 = false;
  s_zm_opts.c0_rh_min           = ZMC::c0_rh_min_default;
  s_zm_opts.c0_sf_lo            = ZMC::c0_sf_lo_default;
  s_zm_opts.c0_sf_hi            = ZMC::c0_sf_hi_default;
  s_zm_opts.c0_sf_p_bot         = ZMC::c0_sf_p_bot_default;
  s_zm_opts.c0_sf_p_top         = ZMC::c0_sf_p_top_default;
  s_zm_opts.c0_t_lo             = ZMC::c0_t_lo_default;
  s_zm_opts.c0_t_hi             = ZMC::c0_t_hi_default;
  s_zm_opts.c0_t_min_frac       = ZMC::c0_t_min_frac_default;

  //
  // set up table values of saturation vapor pressure
  //

  // Add two to make the table slightly too big, just in case.
  const Int plenest = static_cast<Int>(ZMC::tmax-ZMC::tmin) + 3;

  // Allocate SVP table.
  view_1d<Real> estbl("estbl", plenest);
  Kokkos::parallel_for("zm_calculate_estbl", Kokkos::RangePolicy<typename KT::ExeSpace>(0, plenest), KOKKOS_LAMBDA(const int i) {
    estbl(i) = svp_trans(ZMC::tmin + i);
  });

  // FIXME: Intel compiler bug workaround. We need to reallocate view metadata for this static inline member. 
  // We can remove this line once we update C++20 (and classic intel compiler is no longer supported). 
  EKAT_ASSERT_MSG(s_zm_opts.estbl.use_count() == 0,
                  "Internal error: estbl still has a live allocation. "
                  "Ensure zm_finalize_cxx() is called at the end of each C++ ZM unit test "
                  "to release estbl allocation before the next unit test is called.");
  new (&s_zm_opts.estbl) view_1d<Real>();

  s_zm_opts.estbl = estbl;
}

} // namespace zm
} // namespace scream

#endif
