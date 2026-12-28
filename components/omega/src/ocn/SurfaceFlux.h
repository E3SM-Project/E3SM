#ifndef OMEGA_SURFACE_FLUX_H
#define OMEGA_SURFACE_FLUX_H
//===-- ocn/SurfaceFlux.h - Surface Flux Helpers ----------*- C++ -*-===//
//
/// \file
/// \brief Shared surface heat and freshwater flux calculations
//
//===----------------------------------------------------------------------===//

#include "Eos.h"
#include "GlobalConstants.h"
#include "MathUtils.h"

namespace OMEGA {

/// Enthalpy (W/m^2) of the sea-ice meltwater included in SeaIceHeatFlux,
/// taken at the freezing CT of the meltwater (sea-ice salinity when known,
/// otherwise the top-layer salinity). PTop is the sea pressure [Pa] in the
/// top layer.
KOKKOS_INLINE_FUNCTION Real
sfcSeaIceLiqEnthalpy(I4 ICell, Real SaTop, Real PTop, EosType EosChoice,
                     const Array1DReal &SeaIceFreshWaterFlux,
                     const Array1DReal &SeaIceSaltFlux) {
   const Real SeaIceFreshWater = SeaIceFreshWaterFlux(ICell);
   const Real SeaIceSalt       = SeaIceSaltFlux(ICell);
   // Salt released without meltwater (e.g. brine drainage) can make this
   // ratio arbitrarily large, so cap the meltwater salinity at SaTop
   const Real SaSeaIce =
       (SeaIceFreshWater > 0.0_Real && SeaIceSalt > 0.0_Real &&
        SeaIceSalt * Salt2PPt < SaTop * SeaIceFreshWater)
           ? SeaIceSalt / SeaIceFreshWater * Salt2PPt
           : SaTop;
   return SeaIceFreshWater * Cp0Sw *
          Eos::calcCtFreezing(EosChoice, SaSeaIce, PTop, 0.0_Real);
}

/// Surface heat flux used by KPP buoyancy forcing, excluding mass-flux
/// enthalpy carried by the tracer tendency. PTop is the sea pressure [Pa]
/// in the top layer.
KOKKOS_INLINE_FUNCTION Real sfcHeatFluxWithoutMassEnthalpy(
    I4 ICell, Real SaTop, Real PTop, EosType EosChoice,
    const Array1DReal &LongWaveHeatFluxUp,
    const Array1DReal &LongWaveHeatFluxDown,
    const Array1DReal &ShortWaveHeatFlux, const Array1DReal &SensibleHeatFlux,
    const Array1DReal &SeaIceHeatFlux, const Array1DReal &SeaIceFreshWaterFlux,
    const Array1DReal &SeaIceSaltFlux, const Array1DReal &LatentHeatFluxEvap,
    const Array1DReal &SnowFlux, const Array1DReal &IceRunoffFlux) {

   const Real SeaIceLiqEnthalpyEstimate = sfcSeaIceLiqEnthalpy(
       ICell, SaTop, PTop, EosChoice, SeaIceFreshWaterFlux, SeaIceSaltFlux);

   return LongWaveHeatFluxUp(ICell) + LongWaveHeatFluxDown(ICell) +
          ShortWaveHeatFlux(ICell) + SensibleHeatFlux(ICell) +
          SeaIceHeatFlux(ICell) - SeaIceLiqEnthalpyEstimate +
          LatentHeatFluxEvap(ICell) +
          (SnowFlux(ICell) + IceRunoffFlux(ICell)) * -LatIce;
}

/// Net surface freshwater mass flux (kg/m^2/s) entering the top layer.
/// RiverRunoffFrac is the fraction of river runoff that enters the top layer
/// (see RiverRunoffProfile); it is exactly 1 when runoff is not spread.
KOKKOS_INLINE_FUNCTION Real sfcFreshWaterFlux(
    I4 ICell, const Array1DReal &SnowFlux, const Array1DReal &RainFlux,
    const Array1DReal &EvaporationFlux, const Array1DReal &SeaIceFreshWaterFlux,
    const Array1DReal &IceRunoffFlux, const Array1DReal &RiverRunoffFlux,
    Real RiverRunoffFrac) {
   return SnowFlux(ICell) + RainFlux(ICell) + EvaporationFlux(ICell) +
          SeaIceFreshWaterFlux(ICell) + IceRunoffFlux(ICell) +
          RiverRunoffFlux(ICell) * RiverRunoffFrac;
}

/// Vertical profile over which river runoff enters the ocean. When enabled,
/// river runoff is spread vertically over the active layers of each cell
/// with the shape of an exponential decay with depth below the top of the
/// column, renormalized so that the column receives all of the runoff even
/// when it is shallow compared with the e-folding depth. When disabled, all
/// river runoff enters the top active layer.
struct RiverRunoffProfile {
   bool Enabled          = false;
   Real AttenuationDepth = 10.0_Real; ///< e-folding depth [m]

   /// Exponential decay, before renormalization, at the top interface of
   /// layer K, given the top active layer (KTop) of the cell. K may be one
   /// below the bottom active layer, for the sea floor. It is 1 at the top
   /// of the column and 0 below it when spreading is disabled.
   KOKKOS_INLINE_FUNCTION Real transmission(
       I4 ICell, I4 K, I4 KTop, const Array2DReal &GeomZInterface) const {
      if (K <= KTop)
         return 1.0_Real;
      if (!Enabled)
         return 0.0_Real;
      const Real Depth = GeomZInterface(ICell, KTop) - GeomZInterface(ICell, K);
      return Math::exp(Math::max(-Depth / AttenuationDepth, -100.0_Real));
   }

   /// Fraction of a cell's river runoff deposited in layer K, given the top
   /// (KTop) and bottom (KBot) active layers of the cell. The decay across
   /// each layer is divided by its total over the column, so the fractions
   /// over the active layers sum to 1. When spreading is disabled, or the
   /// column is too thin for any decay, the top layer gets exactly 1.
   KOKKOS_INLINE_FUNCTION Real
   fraction(I4 ICell, I4 K, I4 KTop, I4 KBot,
            const Array2DReal &GeomZInterface) const {
      const Real Absorbed =
          1.0_Real - transmission(ICell, KBot + 1, KTop, GeomZInterface);
      if (Absorbed <= 0.0_Real)
         return K == KTop ? 1.0_Real : 0.0_Real;
      return (transmission(ICell, K, KTop, GeomZInterface) -
              transmission(ICell, K + 1, KTop, GeomZInterface)) /
             Absorbed;
   }
};
/// Fraction of the surface shortwave flux that penetrates below Depth (m),
/// using the three-band (near-infrared, red, blue) exponential profile.
KOKKOS_INLINE_FUNCTION Real sfcShortWaveTransmission(
    Real Depth, Real NearIrFraction, Real NearIrCoeff, Real RedFraction,
    Real Kr, Real BlueFraction, Real Kb) {
   return NearIrFraction * Math::exp(-NearIrCoeff * Depth) +
          RedFraction * Math::exp(-Kr * Depth) +
          BlueFraction * Math::exp(-Kb * Depth);
}

/// Fraction of the surface shortwave flux that penetrates below
/// SurfaceBuoyancyDepth (m) in a column of thickness ColumnDepth (m).  All of
/// the shortwave is absorbed in columns shallower than SurfaceBuoyancyDepth.
KOKKOS_INLINE_FUNCTION Real sfcShortWaveTransmissionBelowDepth(
    Real SurfaceBuoyancyDepth, Real ColumnDepth, Real NearIrFraction,
    Real NearIrCoeff, Real RedFraction, Real Kr, Real BlueFraction, Real Kb) {
   if (ColumnDepth <= SurfaceBuoyancyDepth)
      return 0.0_Real;
   return sfcShortWaveTransmission(SurfaceBuoyancyDepth, NearIrFraction,
                                   NearIrCoeff, RedFraction, Kr, BlueFraction,
                                   Kb);
}

} // namespace OMEGA

#endif // OMEGA_SURFACE_FLUX_H
