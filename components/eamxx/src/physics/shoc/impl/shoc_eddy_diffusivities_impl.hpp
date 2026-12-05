#ifndef SHOC_EDDY_DIFFUSIVITIES_IMPL_HPP
#define SHOC_EDDY_DIFFUSIVITIES_IMPL_HPP

#include "shoc_functions.hpp" // for ETI only but harmless for GPU

#include <cmath>

namespace scream {
namespace shoc {

/*
 * Implementation of shoc eddy_diffusivities. Clients should NOT
 * #include this file, but include shoc_functions.hpp instead.
 */

template<typename S, typename D>
KOKKOS_FUNCTION
void Functions<S,D>::eddy_diffusivities(
  const MemberType&            team,
  const Int&                   nlev,
  const Scalar&                 Ckh,
  const Scalar&                 Ckm,
  const Scalar&                 Ck_sh,
  const bool&                  alt_eddy_form,
  const bool&                  do_3d_turb,
  const Scalar&                alt_eddy_ri_crit,
  const Scalar&                alt_eddy_ri_exponent,
  const bool&                  apply_alt_eddy_ri_damping,
  const Scalar&                pblh,
  const uview_1d<const Pack>& zt_grid,
  const uview_1d<const Pack>& tabs,
  const uview_1d<const Pack>& shoc_mix,
  const uview_1d<const Pack>& sterm_zt,
  const uview_1d<const Pack>& isotropy,
  const uview_1d<const Pack>& stab_cor,
  const uview_1d<const Pack>& brunt,
  const uview_1d<const Pack>& shear_strain3d,
  const uview_1d<const Pack>& tke,
  const uview_1d<Pack>&       tkh,
  const uview_1d<Pack>&       tk)
{
  // Parameters

  // Minimum absolute temperature [K] to which apply extra mixing
  const Int tabs_crit = 182;
  // Transition depth [m] above PBL top to allow
  // stability diffusivities
  const Int pbl_trans = 200;
  // Eddy coefficients for stable PBL diffusivities
  const Scalar Ckh_s = 0.1;
  const Scalar Ckm_s = 0.1;
  // A small positive shear floor keeps the local gradient Richardson number
  // finite in quiescent stable layers.
  const Scalar min_shear2 = 1e-12;
  const Scalar ri_crit = alt_eddy_ri_crit > min_shear2 ? alt_eddy_ri_crit : min_shear2;
  const Scalar Ck_sh_safe = Ck_sh > min_shear2 ? Ck_sh : min_shear2;

  const auto s_tabs = ekat::scalarize(tabs);

  const Int nlev_pack = ekat::npack<Pack>(nlev);
  Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev_pack), [&] (const Int& k) {
    // If surface layer temperature is running away, apply extra mixing
    //   based on traditional stable PBL diffusivities that are not damped
    //   by stability functions.
    const Mask condition = (zt_grid(k) < pblh+pbl_trans) && (s_tabs(nlev-1) < tabs_crit);
    tkh(k).set(condition, Ckh_s*ekat::square(shoc_mix(k))*ekat::sqrt(sterm_zt(k)));
    tk(k).set(condition,  Ckm_s*ekat::square(shoc_mix(k))*ekat::sqrt(sterm_zt(k)));

    if (alt_eddy_form) {
      // Apply an additional local stable-boundary-layer constraint to the
      // alternate formulation. Use the full 3-D strain invariant when it is
      // available; otherwise recover the legacy vertical-shear magnitude
      // from sterm_zt, which contains Ck_sh times that magnitude.
      const Pack shear2 = do_3d_turb
                        ? shear_strain3d(k)
                        : sterm_zt(k) / Ck_sh_safe;
      const Pack ri = ekat::max(Pack(0), brunt(k)) /
                      ekat::max(shear2, Pack(min_shear2));
      const Mask ri_damping_mask = (zt_grid(k) < pblh) && apply_alt_eddy_ri_damping;
      Pack ri_factor(1);
      ri_factor.set(ri_damping_mask,
                    Pack(1) / (Pack(1) + ekat::pow(ri / ri_crit, alt_eddy_ri_exponent)));
      tkh(k).set(!condition, Ckh*stab_cor(k)*ri_factor*shoc_mix(k)*ekat::sqrt(tke(k)));
      tk(k).set(!condition,  Ckm*stab_cor(k)*ri_factor*shoc_mix(k)*ekat::sqrt(tke(k)));
    } else {
      // default shoc eddy formulation
      tkh(k).set(!condition, Ckh*isotropy(k)*tke(k));
      tk(k).set(!condition,  Ckm*isotropy(k)*tke(k));
    }
  });
}

template<typename S, typename D>
KOKKOS_FUNCTION
void Functions<S,D>::horizontal_eddy_diffusivities(
  const MemberType&            team,
  const Int&                   nlev,
  const Scalar&                Ckh_horiz,
  const Scalar&                Ckm_horiz,
  const Scalar&                grid_dx,
  const Scalar&                grid_dy,
  const uview_1d<const Pack>& tke,
  const uview_1d<Pack>&       eddy_diff_heat_horiz,
  const uview_1d<Pack>&       eddy_diff_mom_horiz)
{
  const Scalar horiz_length = std::sqrt(grid_dx*grid_dy);
  const Int nlev_pack = ekat::npack<Pack>(nlev);
  Kokkos::parallel_for(Kokkos::TeamVectorRange(team, nlev_pack), [&] (const Int& k) {
    const Pack velocity_scale = ekat::sqrt(tke(k));
    eddy_diff_heat_horiz(k) = Ckh_horiz*horiz_length*velocity_scale;
    eddy_diff_mom_horiz(k)  = Ckm_horiz*horiz_length*velocity_scale;
  });
}

} // namespace shoc
} // namespace scream

#endif
