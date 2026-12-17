#ifndef OMEGA_EOS_H
#define OMEGA_EOS_H
//===-- ocn/Eos.h - Equation of State --------------------*- C++ -*-===//
//
/// \file
/// \brief Contains functors for calculating specific volume
///
/// This header defines functors to be called by the time-stepping scheme
/// to calculate the specific volume based on the choice of EOS
//
//===----------------------------------------------------------------------===//

#include "AuxiliaryState.h"
#include "Config.h"
#include "GlobalConstants.h"
#include "HorzMesh.h"
#include "MachEnv.h"
#include "MathUtils.h"
#include "OmegaKokkos.h"
#include "TimeMgr.h"
#include "VertCoord.h"
#include <Kokkos_Complex.hpp>
#include <string>

namespace OMEGA {

enum class EosType {
   LinearEos,  /// Linear equation of state
   Teos10Eos,  /// Roquet et al. 2015 75 term expansion
   ConstantEos /// Constant specific volume equation of state
};

/// TEOS10 75-term Polynomial Equation of State
class Teos10Eos {
 public:
   /// constructor declaration
   Teos10Eos(const VertCoord *VCoord);

   /// GSW sentinel for invalid outputs and the threshold used to detect it
   static constexpr double GswInvalidValue = 9e15;
   static constexpr double GswErrorLimit   = 1e10;

   /// Double-precision TEOS-10 constants for the device-callable GSW ports.
   /// Independent of Real so single-precision builds retain GSW precision.
   static constexpr double GswCp0 = pcd::seawater_specific_heat_capacity_teos10;
   static constexpr double GswT0 =
       pcd::pure_water_freezing_temperature_reference;
   static constexpr double GswSso  = pcd::ocean_reference_salinity_teos10;
   static constexpr double GswUps  = GswSso / 35.0;
   static constexpr double GswSfac = 0.0248826675584615; // 1 / (40 * GswUps)

   /// Normalization used by the Roquet et al. 2015 75-term polynomial. The
   /// polynomial is written in the normalized variables
   ///    Ss = sqrt((Sa + DeltaS) / SaNorm), Tt = Ct / CtNorm,
   ///    Pp = P * Pa2Db * PNorm
   /// with P the relative pressure in Pa. These are shared by the specific
   /// volume and by its derivatives, so that both are evaluated at exactly
   /// the same normalized state.
   static constexpr Real SaNorm = 40.0 * SS0 / 35.0; ///< salinity scale (g/kg)
   static constexpr Real CtNorm = 40.0;   ///< temperature scale (degC)
   static constexpr Real DeltaS = 24.0;   ///< salinity offset (g/kg)
   static constexpr Real PNorm  = 1.0e-4; ///< pressure scale (1/dbar)

   /// Convert relative pressure P [Pa] (gauge pressure, i.e. absolute
   /// pressure minus the standard atmosphere) to the dimensionless normalized
   /// pressure Pp of the polynomial. The helpers below take Pp rather than a
   /// dimensional pressure.
   KOKKOS_FUNCTION static Real calcNormPressure(const Real P) {
      return P * Pa2Db * PNorm;
   }

   //   The functor takes the full arrays of specific volume (inout),
   //   the team member and the cell index ICell, and the ocean tracers
   //   (conservative) temperature, (absolute) salinity, and relative pressure
   //   (gauge pressure, i.e., absolute pressure minus the standard atmosphere)
   //   as inputs, and outputs the specific volume according to the Roquet et
   //   al. 2015 75 term expansion.
   KOKKOS_FUNCTION void operator()(Array2DReal SpecVol, const TeamMember &Team,
                                   I4 ICell, const Array2DReal &ConservTemp,
                                   const Array2DReal &AbsSalinity,
                                   const Array2DReal &Pressure,
                                   I4 KDisp) const {

      const I4 KMin = MinLayerCell(ICell);
      const I4 KMax = MaxLayerCell(ICell);

      parallelForInner(
          Team, Range{KMin, KMax}, INNER_LAMBDA(int K) {
             Real SpecVolPCoeffs[6];

             /// Calculate the local specific volume polynomial pressure
             /// coefficients with cell center values
             calcPCoeffs(SpecVolPCoeffs, ConservTemp(ICell, K),
                         AbsSalinity(ICell, K));

             /// Calculate the specific volume at the given pressure
             /// If KDisp is 0, we use the current pressure, otherwise
             /// we use the displaced pressure (K + KDisp)
             /// Note: KDisp is only used for TEOS-10, for Linear EOS it
             /// is always 0.
             if (KDisp == 0) {
                // No displacement
                const Real Pp = calcNormPressure(Pressure(ICell, K));
                SpecVol(ICell, K) =
                    calcRefProfile(Pp) + calcDelta(SpecVolPCoeffs, Pp);
             } else {
                // Displacement, use the displaced pressure
                I4 KTmp       = Math::min(K + KDisp, KMax);
                KTmp          = Math::max(KMin, KTmp);
                const Real Pp = calcNormPressure(Pressure(ICell, KTmp));
                SpecVol(ICell, K) =
                    calcRefProfile(Pp) + calcDelta(SpecVolPCoeffs, Pp);
             }
          });
   }

   /// TEOS-10 helpers
   /// Calculate pressure polynomial coefficients for TEOS-10
   KOKKOS_FUNCTION void calcPCoeffs(Real (&SpecVolPCoeffs)[6], const Real Ct,
                                    const Real Sa) const {
      Real Ss = Math::sqrt((Sa + DeltaS) / SaNorm);
      Real Tt = Ct / CtNorm;

      /// Coefficients for the polynomial expansion
      constexpr Real V000 = 1.0769995862e-03;
      constexpr Real V100 = -3.1038981976e-04;
      constexpr Real V200 = 6.6928067038e-04;
      constexpr Real V300 = -8.5047933937e-04;
      constexpr Real V400 = 5.8086069943e-04;
      constexpr Real V500 = -2.1092370507e-04;
      constexpr Real V600 = 3.1932457305e-05;
      constexpr Real V010 = -1.5649734675e-05;
      constexpr Real V110 = 3.5009599764e-05;
      constexpr Real V210 = -4.3592678561e-05;
      constexpr Real V310 = 3.4532461828e-05;
      constexpr Real V410 = -1.1959409788e-05;
      constexpr Real V510 = 1.3864594581e-06;
      constexpr Real V020 = 2.7762106484e-05;
      constexpr Real V120 = -3.7435842344e-05;
      constexpr Real V220 = 3.5907822760e-05;
      constexpr Real V320 = -1.8698584187e-05;
      constexpr Real V420 = 3.8595339244e-06;
      constexpr Real V030 = -1.6521159259e-05;
      constexpr Real V130 = 2.4141479483e-05;
      constexpr Real V230 = -1.4353633048e-05;
      constexpr Real V330 = 2.2863324556e-06;
      constexpr Real V040 = 6.9111322702e-06;
      constexpr Real V140 = -8.7595873154e-06;
      constexpr Real V240 = 4.3703680598e-06;
      constexpr Real V050 = -8.0539615540e-07;
      constexpr Real V150 = -3.3052758900e-07;
      constexpr Real V060 = 2.0543094268e-07;
      constexpr Real V001 = -1.6784136540e-05;
      constexpr Real V101 = 2.4262468747e-05;
      constexpr Real V201 = -3.4792460974e-05;
      constexpr Real V301 = 3.7470777305e-05;
      constexpr Real V401 = -1.7322218612e-05;
      constexpr Real V501 = 3.0927427253e-06;
      constexpr Real V011 = 1.8505765429e-05;
      constexpr Real V111 = -9.5677088156e-06;
      constexpr Real V211 = 1.1100834765e-05;
      constexpr Real V311 = -9.8447117844e-06;
      constexpr Real V411 = 2.5909225260e-06;
      constexpr Real V021 = -1.1716606853e-05;
      constexpr Real V121 = -2.3678308361e-07;
      constexpr Real V221 = 2.9283346295e-06;
      constexpr Real V321 = -4.8826139200e-07;
      constexpr Real V031 = 7.9279656173e-06;
      constexpr Real V131 = -3.4558773655e-06;
      constexpr Real V231 = 3.1655306078e-07;
      constexpr Real V041 = -3.4102187482e-06;
      constexpr Real V141 = 1.2956717783e-06;
      constexpr Real V051 = 5.0736766814e-07;
      constexpr Real V002 = 3.0623833435e-06;
      constexpr Real V102 = -5.8484432984e-07;
      constexpr Real V202 = -4.8122251597e-06;
      constexpr Real V302 = 4.9263106998e-06;
      constexpr Real V402 = -1.7811974727e-06;
      constexpr Real V012 = -1.1736386731e-06;
      constexpr Real V112 = -5.5699154557e-06;
      constexpr Real V212 = 5.4620748834e-06;
      constexpr Real V312 = -1.3544185627e-06;
      constexpr Real V022 = 2.1305028740e-06;
      constexpr Real V122 = 3.9137387080e-07;
      constexpr Real V222 = -6.5731104067e-07;
      constexpr Real V032 = -4.6132540037e-07;
      constexpr Real V132 = 7.7618888092e-09;
      constexpr Real V042 = -6.3352916514e-08;
      constexpr Real V003 = -3.8088938393e-07;
      constexpr Real V103 = 3.6310188515e-07;
      constexpr Real V203 = 1.6746303780e-08;
      constexpr Real V013 = -3.6527006553e-07;
      constexpr Real V113 = -2.7295696237e-07;
      constexpr Real V023 = 2.8695905159e-07;
      constexpr Real V004 = 8.8302421514e-08;
      constexpr Real V104 = -1.1147125423e-07;
      constexpr Real V014 = 3.1454099902e-07;
      constexpr Real V005 = 4.2369007180e-09;

      SpecVolPCoeffs[5] = V005;
      SpecVolPCoeffs[4] = V014 * Tt + V104 * Ss + V004;
      SpecVolPCoeffs[3] =
          (V023 * Tt + V113 * Ss + V013) * Tt + (V203 * Ss + V103) * Ss + V003;
      SpecVolPCoeffs[2] = (((V042 * Tt + V132 * Ss + V032) * Tt +
                            (V222 * Ss + V122) * Ss + V022) *
                               Tt +
                           ((V312 * Ss + V212) * Ss + V112) * Ss + V012) *
                              Tt +
                          (((V402 * Ss + V302) * Ss + V202) * Ss + V102) * Ss +
                          V002;
      SpecVolPCoeffs[1] =
          ((((V051 * Tt + V141 * Ss + V041) * Tt + (V231 * Ss + V131) * Ss +
             V031) *
                Tt +
            ((V321 * Ss + V221) * Ss + V121) * Ss + V021) *
               Tt +
           (((V411 * Ss + V311) * Ss + V211) * Ss + V111) * Ss + V011) *
              Tt +
          ((((V501 * Ss + V401) * Ss + V301) * Ss + V201) * Ss + V101) * Ss +
          V001;
      SpecVolPCoeffs[0] =
          (((((V060 * Tt + V150 * Ss + V050) * Tt + (V240 * Ss + V140) * Ss +
              V040) *
                 Tt +
             ((V330 * Ss + V230) * Ss + V130) * Ss + V030) *
                Tt +
            (((V420 * Ss + V320) * Ss + V220) * Ss + V120) * Ss + V020) *
               Tt +
           ((((V510 * Ss + V410) * Ss + V310) * Ss + V210) * Ss + V110) * Ss +
           V010) *
              Tt +
          (((((V600 * Ss + V500) * Ss + V400) * Ss + V300) * Ss + V200) * Ss +
           V100) *
              Ss +
          V000;
   }

   /// Evaluate pressure polynomial delta for TEOS-10 at the normalized
   /// pressure Pp from calcNormPressure
   KOKKOS_FUNCTION Real calcDelta(const Real (&SpecVolPCoeffs)[6],
                                  const Real Pp) const {

      Real Delta = ((((SpecVolPCoeffs[5] * Pp + SpecVolPCoeffs[4]) * Pp +
                      SpecVolPCoeffs[3]) *
                         Pp +
                     SpecVolPCoeffs[2]) *
                        Pp +
                    SpecVolPCoeffs[1]) *
                       Pp +
                   SpecVolPCoeffs[0];

      return Delta;
   }

   /// Calculate reference profile for TEOS-10 at the normalized pressure Pp
   /// from calcNormPressure
   KOKKOS_FUNCTION Real calcRefProfile(Real Pp) const {
      constexpr Real V00 = -4.4015007269e-05;
      constexpr Real V01 = 6.9232335784e-06;
      constexpr Real V02 = -7.5004675975e-07;
      constexpr Real V03 = 1.7009109288e-08;
      constexpr Real V04 = -1.6884162004e-08;
      constexpr Real V05 = 1.9613503930e-09;

      Real V0 =
          (((((V05 * Pp + V04) * Pp + V03) * Pp + V02) * Pp + V01) * Pp + V00) *
          Pp;
      return V0;
   }

   /// Calculate pressure polynomial coefficients for the derivative of the
   /// TEOS-10 specific volume with respect to the normalized temperature Tt.
   ///
   /// The coefficients are the analytic Tt-derivative of the 75-term
   /// polynomial in calcPCoeffs above: A(i,j,k) = (j+1) * V(i,j+1,k), grouped
   /// here by power of pressure to match the calcPCoeffs/calcDelta split. The
   /// Tt-derivative is one degree lower in pressure than the specific volume
   /// itself, so there are five coefficients rather than six.
   ///
   /// This is the only copy of these coefficients: the thermal expansion
   /// coefficient used by the Brunt-Vaisala frequency is derived from here.
   KOKKOS_FUNCTION static void calcPCoeffsDTt(Real (&DTtPCoeffs)[5],
                                              const Real Ss, const Real Tt) {

      constexpr Real A000 = -1.56497346750e-5;
      constexpr Real A001 = 1.85057654290e-5;
      constexpr Real A002 = -1.17363867310e-6;
      constexpr Real A003 = -3.65270065530e-7;
      constexpr Real A004 = 3.14540999020e-7;
      constexpr Real A010 = 5.55242129680e-5;
      constexpr Real A011 = -2.34332137060e-5;
      constexpr Real A012 = 4.26100574800e-6;
      constexpr Real A013 = 5.73918103180e-7;
      constexpr Real A020 = -4.95634777770e-5;
      constexpr Real A021 = 2.37838968519e-5;
      constexpr Real A022 = -1.38397620111e-6;
      constexpr Real A030 = 2.76445290808e-5;
      constexpr Real A031 = -1.36408749928e-5;
      constexpr Real A032 = -2.53411666056e-7;
      constexpr Real A040 = -4.02698077700e-6;
      constexpr Real A041 = 2.53683834070e-6;
      constexpr Real A050 = 1.23258565608e-6;
      constexpr Real A100 = 3.50095997640e-5;
      constexpr Real A101 = -9.56770881560e-6;
      constexpr Real A102 = -5.56991545570e-6;
      constexpr Real A103 = -2.72956962370e-7;
      constexpr Real A110 = -7.48716846880e-5;
      constexpr Real A111 = -4.73566167220e-7;
      constexpr Real A112 = 7.82747741600e-7;
      constexpr Real A120 = 7.24244384490e-5;
      constexpr Real A121 = -1.03676320965e-5;
      constexpr Real A122 = 2.32856664276e-8;
      constexpr Real A130 = -3.50383492616e-5;
      constexpr Real A131 = 5.18268711320e-6;
      constexpr Real A140 = -1.65263794500e-6;
      constexpr Real A200 = -4.35926785610e-5;
      constexpr Real A201 = 1.11008347650e-5;
      constexpr Real A202 = 5.46207488340e-6;
      constexpr Real A210 = 7.18156455200e-5;
      constexpr Real A211 = 5.85666925900e-6;
      constexpr Real A212 = -1.31462208134e-6;
      constexpr Real A220 = -4.30608991440e-5;
      constexpr Real A221 = 9.49659182340e-7;
      constexpr Real A230 = 1.74814722392e-5;
      constexpr Real A300 = 3.45324618280e-5;
      constexpr Real A301 = -9.84471178440e-6;
      constexpr Real A302 = -1.35441856270e-6;
      constexpr Real A310 = -3.73971683740e-5;
      constexpr Real A311 = -9.76522784000e-7;
      constexpr Real A320 = 6.85899736680e-6;
      constexpr Real A400 = -1.19594097880e-5;
      constexpr Real A401 = 2.59092252600e-6;
      constexpr Real A410 = 7.71906784880e-6;
      constexpr Real A500 = 1.38645945810e-6;

      DTtPCoeffs[4] = A004;
      DTtPCoeffs[3] = A013 * Tt + A103 * Ss + A003;
      DTtPCoeffs[2] = ((A032 * Tt + A122 * Ss + A022) * Tt +
                       (A212 * Ss + A112) * Ss + A012) *
                          Tt +
                      ((A302 * Ss + A202) * Ss + A102) * Ss + A002;
      DTtPCoeffs[1] = (((A041 * Tt + A131 * Ss + A031) * Tt +
                        (A221 * Ss + A121) * Ss + A021) *
                           Tt +
                       ((A311 * Ss + A211) * Ss + A111) * Ss + A011) *
                          Tt +
                      (((A401 * Ss + A301) * Ss + A201) * Ss + A101) * Ss +
                      A001;
      DTtPCoeffs[0] =
          ((((A050 * Tt + A140 * Ss + A040) * Tt + (A230 * Ss + A130) * Ss +
             A030) *
                Tt +
            ((A320 * Ss + A220) * Ss + A120) * Ss + A020) *
               Tt +
           (((A410 * Ss + A310) * Ss + A210) * Ss + A110) * Ss + A010) *
              Tt +
          ((((A500 * Ss + A400) * Ss + A300) * Ss + A200) * Ss + A100) * Ss +
          A000;
   }

   /// Calculate pressure polynomial coefficients for the derivative of the
   /// TEOS-10 specific volume with respect to the normalized salinity Ss.
   ///
   /// As above, these are the analytic Ss-derivative of the 75-term
   /// polynomial: B(i,j,k) = (i+1) * V(i+1,j,k), and this is the only copy of
   /// them; the haline contraction coefficient is derived from here.
   KOKKOS_FUNCTION static void calcPCoeffsDSs(Real (&DSsPCoeffs)[5],
                                              const Real Ss, const Real Tt) {

      constexpr Real B000 = -3.10389819760e-4;
      constexpr Real B001 = 2.42624687470e-5;
      constexpr Real B002 = -5.84844329840e-7;
      constexpr Real B003 = 3.63101885150e-7;
      constexpr Real B004 = -1.11471254230e-7;
      constexpr Real B010 = 3.50095997640e-5;
      constexpr Real B011 = -9.56770881560e-6;
      constexpr Real B012 = -5.56991545570e-6;
      constexpr Real B013 = -2.72956962370e-7;
      constexpr Real B020 = -3.74358423440e-5;
      constexpr Real B021 = -2.36783083610e-7;
      constexpr Real B022 = 3.91373870800e-7;
      constexpr Real B030 = 2.41414794830e-5;
      constexpr Real B031 = -3.45587736550e-6;
      constexpr Real B032 = 7.76188880920e-9;
      constexpr Real B040 = -8.75958731540e-6;
      constexpr Real B041 = 1.29567177830e-6;
      constexpr Real B050 = -3.30527589000e-7;
      constexpr Real B100 = 1.33856134076e-3;
      constexpr Real B101 = -6.95849219480e-5;
      constexpr Real B102 = -9.62445031940e-6;
      constexpr Real B103 = 3.34926075600e-8;
      constexpr Real B110 = -8.71853571220e-5;
      constexpr Real B111 = 2.22016695300e-5;
      constexpr Real B112 = 1.09241497668e-5;
      constexpr Real B120 = 7.18156455200e-5;
      constexpr Real B121 = 5.85666925900e-6;
      constexpr Real B122 = -1.31462208134e-6;
      constexpr Real B130 = -2.87072660960e-5;
      constexpr Real B131 = 6.33106121560e-7;
      constexpr Real B140 = 8.74073611960e-6;
      constexpr Real B200 = -2.55143801811e-3;
      constexpr Real B201 = 1.12412331915e-4;
      constexpr Real B202 = 1.47789320994e-5;
      constexpr Real B210 = 1.03597385484e-4;
      constexpr Real B211 = -2.95341353532e-5;
      constexpr Real B212 = -4.06325568810e-6;
      constexpr Real B220 = -5.60957525610e-5;
      constexpr Real B221 = -1.46478417600e-6;
      constexpr Real B230 = 6.85899736680e-6;
      constexpr Real B300 = 2.32344279772e-3;
      constexpr Real B301 = -6.92888744480e-5;
      constexpr Real B302 = -7.12478989080e-6;
      constexpr Real B310 = -4.78376391520e-5;
      constexpr Real B311 = 1.03636901040e-5;
      constexpr Real B320 = 1.54381356976e-5;
      constexpr Real B400 = -1.05461852535e-3;
      constexpr Real B401 = 1.54637136265e-5;
      constexpr Real B410 = 6.93229729050e-6;
      constexpr Real B500 = 1.91594743830e-4;

      DSsPCoeffs[4] = B004;
      DSsPCoeffs[3] = B013 * Tt + B103 * Ss + B003;
      DSsPCoeffs[2] = ((B032 * Tt + B122 * Ss + B022) * Tt +
                       (B212 * Ss + B112) * Ss + B012) *
                          Tt +
                      ((B302 * Ss + B202) * Ss + B102) * Ss + B002;
      DSsPCoeffs[1] = (((B041 * Tt + B131 * Ss + B031) * Tt +
                        (B221 * Ss + B121) * Ss + B021) *
                           Tt +
                       ((B311 * Ss + B211) * Ss + B111) * Ss + B011) *
                          Tt +
                      (((B401 * Ss + B301) * Ss + B201) * Ss + B101) * Ss +
                      B001;
      DSsPCoeffs[0] =
          ((((B050 * Tt + B140 * Ss + B040) * Tt + (B230 * Ss + B130) * Ss +
             B030) *
                Tt +
            ((B320 * Ss + B220) * Ss + B120) * Ss + B020) *
               Tt +
           (((B410 * Ss + B310) * Ss + B210) * Ss + B110) * Ss + B010) *
              Tt +
          ((((B500 * Ss + B400) * Ss + B300) * Ss + B200) * Ss + B100) * Ss +
          B000;
   }

   /// Evaluate one of the degree-4 derivative pressure polynomials assembled
   /// by calcPCoeffsDTt or calcPCoeffsDSs at the normalized pressure Pp from
   /// calcNormPressure.
   KOKKOS_FUNCTION static Real calcDeltaDeriv(const Real (&DPCoeffs)[5],
                                              const Real Pp) {

      Real DDelta =
          (((DPCoeffs[4] * Pp + DPCoeffs[3]) * Pp + DPCoeffs[2]) * Pp +
           DPCoeffs[1]) *
              Pp +
          DPCoeffs[0];

      return DDelta;
   }

   /// Evaluate the derivative of the TEOS-10 pressure polynomial with respect
   /// to pressure, from the coefficients calcPCoeffs has already assembled for
   /// the specific volume itself. Pp is the normalized pressure from
   /// calcNormPressure and the result is the derivative with respect to Pp.
   KOKKOS_FUNCTION Real calcDeltaDPp(const Real (&SpecVolPCoeffs)[6],
                                     const Real Pp) const {

      Real DDelta =
          (((5.0_Real * SpecVolPCoeffs[5] * Pp + 4.0_Real * SpecVolPCoeffs[4]) *
                Pp +
            3.0_Real * SpecVolPCoeffs[3]) *
               Pp +
           2.0_Real * SpecVolPCoeffs[2]) *
              Pp +
          SpecVolPCoeffs[1];

      return DDelta;
   }

   /// Calculate the derivative of the TEOS-10 reference profile with respect
   /// to pressure. Pp is the normalized pressure from calcNormPressure and the
   /// result is the derivative with respect to Pp. The reference profile does
   /// not depend on temperature or salinity, so it contributes only to the
   /// pressure derivative -- but it must not be left out of that one.
   KOKKOS_FUNCTION Real calcRefProfileDPp(Real Pp) const {
      constexpr Real V00 = -4.4015007269e-05;
      constexpr Real V01 = 6.9232335784e-06;
      constexpr Real V02 = -7.5004675975e-07;
      constexpr Real V03 = 1.7009109288e-08;
      constexpr Real V04 = -1.6884162004e-08;
      constexpr Real V05 = 1.9613503930e-09;

      Real DV0 =
          (((((6.0_Real * V05 * Pp + 5.0_Real * V04) * Pp + 4.0_Real * V03) *
                 Pp +
             3.0_Real * V02) *
                Pp +
            2.0_Real * V01) *
               Pp +
           V00);

      return DV0;
   }

   /// Calculate the TEOS-10 specific volume and its three first derivatives at
   /// a single state. P is the relative pressure (gauge pressure in Pa, i.e.
   /// absolute pressure minus the standard atmosphere). The derivatives are
   /// returned per degC, per (g/kg), and per Pa respectively.
   ///
   /// This is the point-wise entry point: it takes scalars and returns scalars,
   /// with no cell or layer indexing. It is what the unit tests call to check
   /// the polynomial against GSW-C and against finite differences at chosen
   /// states, and it is the form to use anywhere a single state needs to be
   /// evaluated. It is also the single implementation of the derivatives: the
   /// array-level path over the mesh, calcSpecVolAndDerivsOnCells below, calls
   /// this at each cell and layer.
   KOKKOS_FUNCTION void
   calcSpecVolAndDerivsAtPoint(const Real Ct, const Real Sa, const Real P,
                               Real &SpecVol, Real &SpecVolDCt,
                               Real &SpecVolDSa, Real &SpecVolDP) const {

      Real SpecVolPCoeffs[6];
      Real DTtPCoeffs[5];
      Real DSsPCoeffs[5];

      const Real Ss = Math::sqrt((Sa + DeltaS) / SaNorm);
      const Real Tt = Ct / CtNorm;
      const Real Pp = calcNormPressure(P);

      calcPCoeffs(SpecVolPCoeffs, Ct, Sa);
      calcPCoeffsDTt(DTtPCoeffs, Ss, Tt);
      calcPCoeffsDSs(DSsPCoeffs, Ss, Tt);

      SpecVol = calcRefProfile(Pp) + calcDelta(SpecVolPCoeffs, Pp);

      /// Chain rule from the normalized variables of the polynomial to the
      /// physical ones: dTt/dCt = 1 / CtNorm, dSs/dSa = 1 / (2 SaNorm Ss),
      /// and dPp/dP = PNorm * Pa2Db.
      SpecVolDCt = calcDeltaDeriv(DTtPCoeffs, Pp) / CtNorm;
      SpecVolDSa = calcDeltaDeriv(DSsPCoeffs, Pp) * 0.5_Real / (SaNorm * Ss);
      SpecVolDP  = (calcRefProfileDPp(Pp) * PNorm +
                    calcDeltaDPp(SpecVolPCoeffs, Pp) * PNorm) *
                   Pa2Db;
   }

   /// Calculate the TEOS-10 specific volume and its three first derivatives
   /// over the active layers of a cell. Pressure is the relative pressure in
   /// Pa; the derivatives are per degC, per (g/kg), and per Pa. This is the
   /// array-level counterpart of calcSpecVolAndDerivsAtPoint above and is what
   /// Eos::computeSpecVolAndDerivs calls for each cell.
   KOKKOS_FUNCTION void calcSpecVolAndDerivsOnCells(
       Array2DReal SpecVol, Array2DReal SpecVolDCt, Array2DReal SpecVolDSa,
       Array2DReal SpecVolDP, const TeamMember &Team, I4 ICell,
       const Array2DReal &ConservTemp, const Array2DReal &AbsSalinity,
       const Array2DReal &Pressure) const {

      const I4 KMin = MinLayerCell(ICell);
      const I4 KMax = MaxLayerCell(ICell);

      parallelForInner(
          Team, Range{KMin, KMax}, INNER_LAMBDA(int K) {
             calcSpecVolAndDerivsAtPoint(
                 ConservTemp(ICell, K), AbsSalinity(ICell, K),
                 Pressure(ICell, K), SpecVol(ICell, K), SpecVolDCt(ICell, K),
                 SpecVolDSa(ICell, K), SpecVolDP(ICell, K));
          });
   }

   /// Calculate 2nd derivative of Gibbs wrt pot temp at ref P for TEOS-10,
   /// from Absolute Salinity Sa [g/kg] and potential temperature Pt [degC]
   /// (as in GSW's gsw_gibbs_pt0_pt0)
   template <typename Scalar>
   static KOKKOS_FUNCTION Scalar calcGibbsDerivPt0Pt0(Scalar Sa, Scalar Pt) {
      Scalar x2 = Scalar(GswSfac) * Sa;
      Scalar x  = Kokkos::sqrt(x2);
      Scalar y  = Pt * 0.025;

      Scalar g03 =
          -24715.571866078 +
          y * (4420.4472249096725 +
               y * (-1778.231237203896 +
                    y * (1160.5182516851419 +
                         y * (-569.531539542516 + y * 128.13429152494615))));

      Scalar g08 =
          x2 *
          (1760.062705994408 +
           x * (-86.1329351956084 +
                x * (-137.1145018408982 +
                     y * (296.20061691375236 +
                          y * (-205.67709290374563 + 49.9394019139016 * y))) +
                y * (-60.136422517125 + y * 10.50720794170734)) +
           y * (-1351.605895580406 +
                y * (1097.1125373015109 +
                     y * (-433.20648175062206 + 63.905091254154904 * y))));

      return ((g03 + g08) * 0.000625);
   }

   /// Calculate Pot Temmperature from Conservative Temp
   template <typename Scalar>
   static KOKKOS_FUNCTION Scalar calcPtFromCt(Scalar Sa, Scalar Ct) {
      constexpr Scalar a0 = -1.446013646344788e-2;
      constexpr Scalar a1 = -3.305308995852924e-3;
      constexpr Scalar a2 = 1.062415929128982e-4;
      constexpr Scalar a3 = 9.477566673794488e-1;
      constexpr Scalar a4 = 2.166591947736613e-3;
      constexpr Scalar a5 = 3.828842955039902e-3;
      constexpr Scalar b0 = 1.000000000000000e0;
      constexpr Scalar b1 = 6.506097115635800e-4;
      constexpr Scalar b2 = 3.830289486850898e-3;
      constexpr Scalar b3 = 1.247811760368034e-6;
      Scalar a5ct, b3ct, ct_factor, pt_num, pt_recden, ct_diff;
      Scalar pt, pt_old, ptm, dpt_dct, s1;

      // Negative salinity would give NaN in sqrt(Sa) below
      Sa = Kokkos::max(Sa, Scalar(0.0));

      s1 = Sa / Scalar(GswUps);

      a5ct = a5 * Ct;
      b3ct = b3 * Ct;

      ct_factor = (a3 + a4 * s1 + a5ct);
      pt_num    = a0 + s1 * (a1 + a2 * s1) + Ct * ct_factor;
      pt_recden = 1.0 / (b0 + b1 * s1 + Ct * (b2 + b3ct));
      pt        = pt_num * pt_recden;

      dpt_dct = pt_recden * (ct_factor + a5ct - (b2 + b3ct + b3ct) * pt);

      ct_diff = calcCtFromPt(Sa, pt) - Ct;
      pt_old  = pt;
      pt      = pt_old - ct_diff * dpt_dct;
      ptm     = 0.5 * (pt + pt_old);

      dpt_dct = -Scalar(GswCp0) /
                ((ptm + Scalar(GswT0)) * calcGibbsDerivPt0Pt0(Sa, ptm));

      pt      = pt_old - ct_diff * dpt_dct;
      ct_diff = calcCtFromPt(Sa, pt) - Ct;
      pt_old  = pt;
      return (pt_old - ct_diff * dpt_dct);
   }

   /// Calculate Conservative Temmperature from Potential Temp
   template <typename Scalar>
   static KOKKOS_FUNCTION Scalar calcCtFromPt(Scalar Sa, Scalar Pt) {
      Scalar x2, x, y, pot_enthalpy;

      // Negative salinity would give NaN in sqrt(x2) below
      Sa = Kokkos::max(Sa, Scalar(0.0));

      x2 = Scalar(GswSfac) * Sa;
      x  = Kokkos::sqrt(x2);
      y  = Pt * 0.025e0; /*! normalize for F03 and F08 */
      pot_enthalpy =
          61.01362420681071e0 +
          y * (168776.46138048015e0 +
               y * (-2735.2785605119625e0 +
                    y * (2574.2164453821433e0 +
                         y * (-1536.6644434977543e0 +
                              y * (545.7340497931629e0 +
                                   (-50.91091728474331e0 -
                                    18.30489878927802e0 * y) *
                                       y))))) +
          x2 *
              (268.5520265845071e0 +
               y * (-12019.028203559312e0 +
                    y * (3734.858026725145e0 +
                         y * (-2046.7671145057618e0 +
                              y * (465.28655623826234e0 +
                                   (-0.6370820302376359e0 -
                                    10.650848542359153e0 * y) *
                                       y)))) +
               x * (937.2099110620707e0 +
                    y * (588.1802812170108e0 + y * (248.39476522971285e0 +
                                                    (-3.871557904936333e0 -
                                                     2.6268019854268356e0 * y) *
                                                        y)) +
                    x * (-1687.914374187449e0 +
                         x * (246.9598888781377e0 +
                              x * (123.59576582457964e0 -
                                   48.5891069025409e0 * x)) +
                         y * (936.3206544460336e0 +
                              y * (-942.7827304544439e0 +
                                   y * (369.4389437509002e0 +
                                        (-33.83664947895248e0 -
                                         9.987880382780322e0 * y) *
                                            y))))));

      return (pot_enthalpy / Scalar(GswCp0));
   }

   /// Calculates freezing Conservative Temperature [degC] using the TEOS-10
   /// polynomial from GSW (gsw_ct_freezing_poly; polynomial error in
   /// [-5e-4, 6e-4] K).
   /// \param Sa Absolute Salinity [g/kg]
   /// \param P Sea pressure [Pa] (absolute pressure minus the standard
   ///        atmosphere), as in Omega's pressure fields
   ///        (gsw_ct_freezing_poly takes dbar instead)
   /// \param SaturationFract Saturation fraction of dissolved air [0-1]
   static KOKKOS_FUNCTION Real calcCtFreezingTeos10(
       const Real Sa, const Real P, const Real SaturationFract) {
      constexpr Real Sso = 35.16504;

      // Note: a = 0.502500117621 / Sso
      constexpr Real A = 0.014289763856964;
      constexpr Real B = 0.057000649899720;

      // Negative salinity would give NaN in sqrt(Sar) below
      const Real SaPos = Math::max(Sa, 0.0_Real);

      Real Sar = SaPos * 1.0e-2;
      Real X   = Math::sqrt(Sar);
      // GSW's reduced pressure (dbar * 1e-4) is the same as the normalized
      // pressure of the 75-term polynomial
      const Real Pr = calcNormPressure(P);

      Real CtFreez = calcFreezingPoly<FreezingPolyCt>(Sar, X, Pr);

      /* Adjust for the effects of dissolved air */
      CtFreez = CtFreez - SaturationFract * (1e-3) * (2.4 - A * SaPos) *
                              (1.0 + B * (1.0 - SaPos / Sso));

      return CtFreez;
   }

   /*
    * Copyright (c) 2011, SCOR/IAPSO WG127 (Scientific Committee on Oceanic
    * Research/International Association for the Physical Sciences of the
    * Oceans, Working Group 127). All rights reserved.
    *
    * Redistribution and use, in source and binary forms, without modification,
    * is permitted provided that the following conditions are met:
    *
    * Redistributions of source code must retain the above copyright notice,
    * this list of conditions and the following disclaimer.
    *
    * Redistributions in binary form must reproduce the above copyright
    * notice, this list of conditions and the following disclaimer in the
    * documentation and/or other materials provided with the distribution.
    *
    * Neither the name of SCOR/IAPSO WG127 nor the names of its contributors
    * may be used to endorse or promote products derived from this software
    * without specific prior written permission.
    *
    * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
    * "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
    * TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
    * PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER
    * OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
    * EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
    * PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
    * PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
    * LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
    * NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
    * SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
    */

   /// Ice potential temperature [degC] from potential enthalpy [J/kg].
   /// Polynomial and coefficients from the GSW Oceanographic Toolbox.
   static KOKKOS_FUNCTION double calcPtFromPotEnthalpyIcePoly(double H) {
      return 2.533588268773218e2 +
             H * (2.594351081876611e-3 +
                  H * (1.765077810213815e-8 +
                       H * (7.768070564290540e-14 +
                            H * (2.034842254277530e-19 +
                                 H * (3.220014531712841e-25 +
                                      H * (2.845172809636068e-31 +
                                           H * 1.094005878892950e-37))))));
   }

   /// Ice potential enthalpy [J/kg] from potential temperature [degC].
   /// Polynomial and iteration from the GSW Oceanographic Toolbox.
   static KOKKOS_FUNCTION double calcPotEnthalpyFromPtIcePoly(double Pt) {
      double H =
          -3.333601570157700e5 +
          Pt * (2.096693916810367e3 +
                Pt * (3.687110754043292 +
                      Pt * (4.559401565980682e-4 +
                            Pt * (-2.516011957758120e-6 +
                                  Pt * (-1.040364574632784e-8 +
                                        Pt * (-1.701786588412454e-10 +
                                              Pt * -7.667191301635057e-13))))));

      double Deriv = calcPtFromPotEnthalpyIcePolyDeriv(H);
      for (int I = 0; I < 5; ++I) {
         const double Old = H;
         const double F   = calcPtFromPotEnthalpyIcePoly(Old) - Pt;
         H                = Old - F / Deriv;
         Deriv            = calcPtFromPotEnthalpyIcePolyDeriv(0.5 * (H + Old));
         H                = Old - F / Deriv;
      }
      return H;
   }

   /// In-situ ice temperature [degC] from potential temperature at zero
   /// pressure [degC] and gauge pressure [Pa].
   static KOKKOS_FUNCTION double calcTFromPt0Ice(double Pt, double P) {
      const double Pr = P * 1.0e-4;
      double T =
          Pt -
          Pr *
              (-2.259745637898635e-4 +
               Pr * (1.486236778150360e-9 + 6.257869607978536e-12 * Pt) +
               Pt * (-5.253795281359302e-7 +
                     Pt * (6.752596995671330e-9 + 2.082992190070936e-11 * Pt)));
      T = Kokkos::max(T, -GswT0);
      if (T < -273.0)
         T += 0.05;

      const double Entropy = -calcGibbsIceTemperature(Pt, 0.0, false);
      double Deriv         = -calcGibbsIceTemperature(T, Pr, true);
      for (int I = 0; I < 3; ++I) {
         const double Old = T;
         const double F   = -calcGibbsIceTemperature(Old, Pr, false) - Entropy;
         T                = Old - F / Deriv;
         Deriv            = -calcGibbsIceTemperature(0.5 * (T + Old), Pr, true);
         T                = Old - F / Deriv;
      }

      if (T < -273.0) {
         T = Pt -
             Pr * (-5.849191185294459e-15 +
                   Pr * (9.330347971181604e-11 + 3.415888886921213e-13 * Pt) +
                   Pt * (1.064901553161811e-12 +
                         Pt * (-1.454060359158787e-10 -
                               5.323461372791532e-13 * Pt)));
         Deriv = -calcGibbsIceTemperature(T + 0.01, Pr, true);
         for (int I = 0; I < 3; ++I) {
            const double Old = T;
            const double F = -calcGibbsIceTemperature(Old, Pr, false) - Entropy;
            T              = Old - F / Deriv;
            Deriv = -calcGibbsIceTemperature(0.5 * (T + Old) + 0.01, Pr, true);
            T     = Old - F / Deriv;
         }
      }
      return T;
   }

   /// In-situ ice enthalpy [J/kg] from temperature [degC] and pressure [Pa].
   static KOKKOS_FUNCTION double calcEnthalpyIce(double T, double P) {
      double Tau, G0;
      Complex T1, T2, R1, R2;
      calcIceGibbsTerms(T, P * IceRecPt, Tau, G0, T1, T2, R1, R2);
      const Complex SqTauT1 = (Tau * Tau) / (T1 * T1);
      const Complex SqTauT2 = (Tau * Tau) / (T2 * T2);
      const Complex G       = R1 * T1 * (Kokkos::log(1.0 - SqTauT1) + SqTauT1) +
                              R2 * T2 * (Kokkos::log(1.0 - SqTauT2) + SqTauT2);
      return G0 + 273.16 * G.real();
   }

   /// In-situ ice entropy [J/(kg K)] and heat capacity [J/(kg K)].
   /// Temperature is in degC and gauge pressure is in Pa.
   static KOKKOS_FUNCTION double calcEntropyIce(double T, double P) {
      return -3.32733756492168e3 -
             calcGibbsIceTemperature(T, P * 1.0e-4, false);
   }

   static KOKKOS_FUNCTION double calcCpIce(double T, double P) {
      return -(T + GswT0) * calcGibbsIceTemperature(T, P * 1.0e-4, true);
   }

   /// In-situ ice Gibbs energy [J/kg], with pressure in Pa.
   static KOKKOS_FUNCTION double calcGibbsIce(double T, double P) {
      double Tau, G0;
      Complex T1, T2, R1, R2;
      calcIceGibbsTerms(T, P * IceRecPt, Tau, G0, T1, T2, R1, R2);
      const Complex TauT1   = Tau / T1;
      const Complex TauT2   = Tau / T2;
      const Complex SqTauT1 = TauT1 * TauT1;
      const Complex SqTauT2 = TauT2 * TauT2;
      const Complex G = R1 * (Tau * Kokkos::log((1.0 + TauT1) / (1.0 - TauT1)) +
                              T1 * (Kokkos::log(1.0 - SqTauT1) - SqTauT1)) +
                        R2 * (Tau * Kokkos::log((1.0 + TauT2) / (1.0 - TauT2)) +
                              T2 * (Kokkos::log(1.0 - SqTauT2) - SqTauT2));
      return G0 - 273.16 * (-3.32733756492168e3 * Tau - G.real());
   }

   /// In-situ freezing temperature [degC] using the exact TEOS-10 equations.
   /// Sa is in g/kg, P is gauge pressure in Pa, and Air is the saturation
   /// fraction of dissolved air.
   static KOKKOS_FUNCTION double calcTFreezingExact(double Sa, double P,
                                                    double Air) {
      const double S             = Sa * 1.0e-2;
      const double X             = Kokkos::sqrt(S);
      const double Z             = P * 1.0e-8;
      const double AirCorrection = Air * 1.0e-3 * (2.4 - Sa / (2.0 * GswSso));
      double T = calcFreezingPoly<FreezingPolyT>(S, X, Z) - AirCorrection;
      double Deriv =
          1.0e3 * calcChemPotentialWaterTDeriv(Sa, T, P) + calcEntropyIce(T, P);
      double Old = T;
      double F =
          1.0e3 * calcChemPotentialWater(Sa, Old, P) - calcGibbsIce(Old, P);
      T                = Old - F / Deriv;
      const double Mid = 0.5 * (T + Old);
      Deriv            = 1.0e3 * calcChemPotentialWaterTDeriv(Sa, Mid, P) +
                         calcEntropyIce(Mid, P);
      T                = Old - F / Deriv;
      Old              = T;
      F = 1.0e3 * calcChemPotentialWater(Sa, Old, P) - calcGibbsIce(Old, P);
      return Old - F / Deriv - AirCorrection;
   }

   /// Exact seawater dilution coefficient [J/g], with Sa in g/kg,
   /// temperature in degC and gauge pressure in Pa.
   static KOKKOS_FUNCTION double
   calcDilutionCoefficientExact(double Sa, double T, double P) {
      const double X2 = GswSfac * Sa;
      const double X  = Kokkos::sqrt(X2);
      const double Y  = T * 0.025;
      const double Z  = P * 1.0e-8;
      double G =
          2.0 *
          (8103.20462414788 +
           Y * (2175.341332000392 +
                Y * (-274.2290036817964 +
                     Y * (197.4670779425016 +
                          Y * (-68.5590309679152 + 9.98788038278032 * Y))) -
                90.6734234051316 * Z) +
           1.5 * X *
               (-5458.34205214835 - 980.14153344888 * Y +
                (4.0 / 3.0) * X *
                    (2247.60742726704 - 340.1237483177863 * 1.25 * X +
                     220.542973797483 * Y) +
                180.142097805543 * Z) +
           Z * (-219.1676534131548 +
                (-16.32775915649044 - 120.7020447884644 * Z) * Z));
      G = X2 * G +
          X * (-7296.43987145382 +
               Z * (598.378809221703 +
                    Z * (-156.8822727844005 +
                         (204.1334828179377 - 10.23755797323846 * Z) * Z)) +
               Y * (-1480.222530425046 +
                    Z * (-525.876123559641 +
                         (249.57717834054571 - 88.449193048287 * Z) * Z) +
                    Y * (-129.1994027934126 +
                         Z * (1149.174198007428 +
                              Z * (-162.5751787551336 + 76.9195462169742 * Z)) +
                         Y * (-30.0682112585625 - 1380.9597954037708 * Z +
                              Y * (2.626801985426835 +
                                   703.695562834065 * Z))))) +
          11625.62913253464 + 1702.453469893412 * Y;
      return 0.25 * GswSfac * G;
   }

   /// Salinity derivative of exact freezing temperature [K/(g/kg)].
   static KOKKOS_FUNCTION double calcTFreezingSaExact(double Sa, double P,
                                                      double Air) {
      const double T = calcTFreezingExact(Sa, P, Air);
      const double Denom =
          1.0e3 * calcChemPotentialWaterTDeriv(Sa, T, P) + calcEntropyIce(T, P);
      return calcDilutionCoefficientExact(Sa, T, P) / Denom +
             Air * 1.0e-3 / (2.0 * GswSso);
   }

   /// Equilibrium salinity, conservative temperature and ice mass fraction
   /// from bulk salinity [g/kg], potential enthalpy [J/kg] and pressure [Pa].
   static KOKKOS_FUNCTION void
   calcFrazilPropertiesPotentialPoly(double SaBulk, double HBulk, double P,
                                     double &SaFinal, double &CtFinal,
                                     double &WIceFinal) {
      if (!Math::isfinite(SaBulk) || !Math::isfinite(HBulk) ||
          !Math::isfinite(P)) {
         SaFinal = CtFinal = WIceFinal = GswInvalidValue;
         return;
      }
      constexpr double F[] = {
          -9.041191886754806e-1, 4.169608567309818e-2,  -9.325971761333677e-3,
          4.699055851002199e-2,  -3.086923404061666e-2, 1.057761186019000e-2,
          -7.349302346007727e-2, 1.444842576424337e-1,  -1.408425967872030e-1,
          1.070981398567760e-1,  -1.768451760854797e-2, -4.013688314067293e-1,
          7.209753205388577e-1,  -1.807444462285120e-1, 1.362305015808993e-1,
          -9.500974920072897e-1, 1.192134856624248,     -9.191161283559850e-2,
          -1.008594411490973,    8.020279271484482e-1,  -3.930534388853466e-1,
          -2.026853316399942e-2, -2.722731069001690e-2, 5.032098120548072e-2,
          -2.354888890484222e-2, -2.454090179215001e-2, 4.125987229048937e-2,
          -3.533404753585094e-2, 3.766063025852511e-2,  -3.358409746243470e-2,
          -2.242158862056258e-2, 2.102254738058931e-2,  -3.048635435546108e-2,
          -1.996293091714222e-2, 2.577703068234217e-2,  -1.292053030649309e-2};
      constexpr double G[] = {
          3.332286683867741e5,  1.416532517833479e4,  -1.021129089258645e4,
          2.356370992641009e4,  -8.483432350173174e3, 2.279927781684362e4,
          1.506238790315354e4,  4.194030718568807e3,  -3.146939594885272e5,
          -7.549939721380912e4, 2.790535212869292e6,  1.078851928118102e5,
          -1.062493860205067e7, 2.082909703458225e7,  -2.046810820868635e7,
          8.039606992745191e6,  -2.023984705844567e4, 2.871769638352535e4,
          -1.444841553038544e4, 2.261532522236573e4,  -2.090579366221046e4,
          -1.128417003723530e4, 3.222965226084112e3,  -1.226388046175992e4,
          1.506847628109789e4,  -4.584670946447444e4, 1.596119496322347e4,
          -6.338852410446789e4, 8.951570926106525e4};

      const double Pdbar = P * 1.0e-4;
      double CtFreezing, CtSa, HIce, HIceSa;
      calcFrazilFreezingPoly(SaBulk, Pdbar, false, CtFreezing, CtSa);
      const double Func0 = HBulk - GswCp0 * CtFreezing;
      if (Func0 >= 0.0) {
         SaFinal   = SaBulk;
         CtFinal   = HBulk / GswCp0;
         WIceFinal = 0.0;
         return;
      }

      const double X = SaBulk * 1e-2;
      const double Y = Func0 / 3e5;
      const double Z = Pdbar * 1e-4;
      double W =
          Y *
          (F[0] + X * (F[1] + X * (F[2] + X * (F[3] + X * (F[4] + F[5] * X)))) +
           Y * (F[6] + X * (F[7] + X * (F[8] + X * (F[9] + F[10] * X))) +
                Y * (F[11] + X * (F[12] + X * (F[13] + F[14] * X)) +
                     Y * (F[15] + X * (F[16] + F[17] * X) +
                          Y * (F[18] + F[19] * X + F[20] * Y)))) +
           Z * (F[21] + X * (F[22] + X * (F[23] + F[24] * X)) +
                Y * (X * (F[25] + F[26] * X) +
                     Y * (F[27] + F[28] * X + F[29] * Y)) +
                Z * (F[30] + X * (F[31] + F[32] * X) +
                     Y * (F[33] + F[34] * X + F[35] * Y))));
      if (!Math::isfinite(W) || W > 0.9) {
         SaFinal = CtFinal = WIceFinal = GswInvalidValue;
         return;
      }
      double Sa = SaBulk / (1.0 - W);
      calcFrazilFreezingPoly(Sa, Pdbar, false, CtFreezing, CtSa);
      calcFrazilFreezingPoly(Sa, Pdbar, true, HIce, HIceSa);
      double Func     = HBulk - (1.0 - W) * GswCp0 * CtFreezing - W * HIce;
      const double Xa = Sa * 1e-2;
      const double MeanDeriv =
          G[0] + Xa * (G[1] + Xa * (G[2] + Xa * (G[3] + G[4] * Xa))) +
          W * (Xa * (G[5] + Xa * (G[6] + G[7] * Xa)) +
               W * (Xa * (G[8] + G[9] * Xa) +
                    W * Xa *
                        (G[10] + G[11] * Xa +
                         W * (G[12] +
                              W * (G[13] + W * (G[14] + G[15] * W)))))) +
          Z * (G[16] + Xa * (G[17] + G[18] * Xa) +
               W * (G[19] + W * (G[20] + G[21] * W) +
                    Xa * (G[22] + G[23] * Xa * W)) +
               Z * (G[24] + Xa * (G[25] + G[26] * Xa) +
                    W * (G[27] + G[28] * W)));
      W -= Func / MeanDeriv;
      if (!Math::isfinite(W) || W >= 1.0) {
         SaFinal = CtFinal = WIceFinal = GswInvalidValue;
         return;
      }
      Sa = SaBulk / (1.0 - W);
      calcFrazilFreezingPoly(Sa, Pdbar, false, CtFreezing, CtSa);
      calcFrazilFreezingPoly(Sa, Pdbar, true, HIce, HIceSa);
      const double Deriv = GswCp0 * CtFreezing - HIce -
                           Sa * (GswCp0 * CtSa + W * HIceSa / (1.0 - W));
      int Iterations     = 3;
      if (W >= 0.0 && W <= 0.20 && Sa > 15.0 && Sa < 60.0 && Pdbar <= 3000.0)
         Iterations = 1;
      else if (W >= 0.0 && W <= 0.85 && Sa > 0.0 && Sa < 120.0 &&
               Pdbar <= 3500.0)
         Iterations = 2;
      for (int I = 0; I < Iterations; ++I) {
         if (I > 0) {
            calcFrazilFreezingPoly(Sa, Pdbar, false, CtFreezing, CtSa);
            calcFrazilFreezingPoly(Sa, Pdbar, true, HIce, HIceSa);
         }
         Func = HBulk - (1.0 - W) * GswCp0 * CtFreezing - W * HIce;
         W -= Func / Deriv;
         if (!Math::isfinite(W) || W > 0.9) {
            SaFinal = CtFinal = WIceFinal = GswInvalidValue;
            return;
         }
         Sa = SaBulk / (1.0 - W);
      }
      if (W < 0.0) {
         SaFinal   = SaBulk;
         CtFinal   = HBulk / GswCp0;
         WIceFinal = 0.0;
      } else {
         SaFinal = Sa;
         calcFrazilFreezingPoly(Sa, Pdbar, false, CtFinal, CtSa);
         WIceFinal = W;
      }
      if (!Math::isfinite(SaFinal) || !Math::isfinite(CtFinal) ||
          !Math::isfinite(WIceFinal)) {
         SaFinal = CtFinal = WIceFinal = GswInvalidValue;
      }
   }

   /// Potential temperature [degC] from in-situ temperature and pressure [Pa].
   static KOKKOS_FUNCTION double calcPt0FromTExact(double Sa, double T,
                                                   double P) {
      const double Pdbar = P * 1.0e-4;
      const double S1    = Sa / GswUps;
      double Pt          = T + Pdbar * calcPtShiftPoly(S1, T, Pdbar);
      double Deriv =
          GswCp0 / ((GswT0 + Pt) * (1.0 - 0.05 * (1.0 - Sa / GswSso)));
      const double Entropy = calcEntropyPart(Sa, T, P);
      for (int I = 0; I < 2; ++I) {
         const double Old = Pt;
         const double F   = calcEntropyPartZero(Sa, Old) - Entropy;
         Pt               = Old - F / Deriv;
         Deriv            = -calcGibbsDerivPt0Pt0(Sa, 0.5 * (Pt + Old));
         Pt               = Old - F / Deriv;
      }
      return Pt;
   }

   /// In-situ temperature [degC] from conservative temperature and pressure
   /// [Pa].
   static KOKKOS_FUNCTION double calcTFromCtExact(double Sa, double Ct,
                                                  double P) {
      const double Pt    = calcPtFromCt(Sa, Ct);
      const double Pdbar = P * 1.0e-4;
      const double S1    = Sa / GswUps;
      double T           = Pt - Pdbar * calcPtShiftPoly(S1, Pt, Pdbar);
      double Deriv =
          GswCp0 / ((GswT0 + T) * (1.0 - 0.05 * (1.0 - Sa / GswSso)));
      const double Entropy = calcEntropyPart(Sa, Pt, 0.0);
      for (int I = 0; I < 2; ++I) {
         const double Old = T;
         const double F   = calcEntropyPart(Sa, Old, P) - Entropy;
         T                = Old - F / Deriv;
         Deriv            = -calcGibbsTemperature2(Sa, 0.5 * (T + Old), P);
         T                = Old - F / Deriv;
      }
      return T;
   }

   /// Conservative temperature [degC] from in-situ temperature and pressure
   /// [Pa].
   static KOKKOS_FUNCTION double calcCtFromTExact(double Sa, double T,
                                                  double P) {
      return calcCtFromPt(Sa, calcPt0FromTExact(Sa, T, P));
   }

   /// Conservative freezing temperature [degC], with gauge pressure in Pa.
   static KOKKOS_FUNCTION double calcCtFreezingExact(double Sa, double P,
                                                     double Air) {
      return calcCtFromTExact(Sa, calcTFreezingExact(Sa, P, Air), P);
   }

   /// Exact seawater enthalpy [J/kg] from conservative temperature and
   /// gauge pressure [Pa].
   static KOKKOS_FUNCTION double calcEnthalpyCtExact(double Sa, double Ct,
                                                     double P) {
      const double T = calcTFromCtExact(Sa, Ct, P);
      double G, GT;
      calcGibbsEnergyAndT(Sa, T, P, G, GT);
      return G - (T + GswT0) * GT;
   }

   /// Salinity and conservative-temperature derivatives of exact enthalpy.
   static KOKKOS_FUNCTION void
   calcEnthalpyCtDerivativesExact(double Sa, double Ct, double P, double &HSa,
                                  double &HCt) {
      const double T     = calcTFromCtExact(Sa, Ct, P);
      const double Pt    = calcPtFromCt(Sa, Ct);
      const double Ratio = (GswT0 + T) / (GswT0 + Pt);
      HCt                = GswCp0 * Ratio;
      HSa =
          calcGibbsSaltPart(Sa, T, P) - Ratio * calcGibbsSaltPart(Sa, Pt, 0.0);
   }

   /// Salinity derivative of conservative freezing temperature [K/(g/kg)].
   static KOKKOS_FUNCTION double calcCtFreezingSaExact(double Sa, double P,
                                                       double Air) {
      const double T    = calcTFreezingExact(Sa, P, Air);
      const double Pt   = calcPt0FromTExact(Sa, T, P);
      const double CtSa = (calcGibbsSaltPart(Sa, Pt, 0.0) -
                           (GswT0 + Pt) * calcGibbsSaltTPart(Sa, T, P)) /
                          GswCp0;
      const double CtT =
          -(GswT0 + Pt) * calcGibbsTemperature2(Sa, T, P) / GswCp0;
      return CtSa + CtT * calcTFreezingSaExact(Sa, P, Air);
   }

   /// Conservative temperature from exact seawater enthalpy [J/kg].
   static KOKKOS_FUNCTION double calcCtFromEnthalpyExact(double Sa, double H,
                                                         double P) {
      const double CtFreeze = calcCtFreezingExact(Sa, P, 0.0);
      const double HFreeze  = calcEnthalpyCtExact(Sa, CtFreeze, P);
      if (H < HFreeze - GswCp0)
         return GswInvalidValue;
      const double H40 = calcEnthalpyCtExact(Sa, 40.0, P);
      if (H > H40)
         return GswInvalidValue;

      double Ct =
          CtFreeze + (40.0 - CtFreeze) * (H - HFreeze) / (H40 - HFreeze);
      double HSa, HCt;
      calcEnthalpyCtDerivativesExact(Sa, Ct, P, HSa, HCt);
      const double Old = Ct;
      const double F   = calcEnthalpyCtExact(Sa, Old, P) - H;
      Ct               = Old - F / HCt;
      calcEnthalpyCtDerivativesExact(Sa, 0.5 * (Ct + Old), P, HSa, HCt);
      return Old - F / HCt;
   }

   /// Exact equilibrium of seawater and ice from bulk enthalpy [J/kg].
   static KOKKOS_FUNCTION void calcFrazilPropertiesExact(double SaBulk,
                                                         double HBulk, double P,
                                                         double &SaFinal,
                                                         double &CtFinal,
                                                         double &WIceFinal) {
      double CtFreeze    = calcCtFreezingExact(SaBulk, P, 0.0);
      const double Func0 = HBulk - calcEnthalpyCtExact(SaBulk, CtFreeze, P);
      if (Func0 >= 0.0) {
         SaFinal   = SaBulk;
         CtFinal   = calcCtFromEnthalpyExact(SaBulk, HBulk, P);
         WIceFinal = 0.0;
         return;
      }

      const double MeanDeriv = 3.347814e5 -
                               5.0e-2 * Func0 * (1.0 + 6.9e-7 * Func0) -
                               2.21 * (P * 1.0e-4);
      double W               = Kokkos::min(-Func0 / MeanDeriv, 0.95);
      double Sa              = SaBulk / (1.0 - W);
      if (Sa < 0.0 || Sa > 120.0) {
         SaFinal = CtFinal = WIceFinal = GswInvalidValue;
         return;
      }

      CtFreeze       = calcCtFreezingExact(Sa, P, 0.0);
      double HFreeze = calcEnthalpyCtExact(Sa, CtFreeze, P);
      double TFreeze = calcTFreezingExact(Sa, P, 0.0);
      double HIce    = calcEnthalpyIce(TFreeze, P);
      double CpIce   = calcCpIce(TFreeze, P);
      double HSa, HCt;
      calcEnthalpyCtDerivativesExact(Sa, CtFreeze, P, HSa, HCt);
      double CtSa  = calcCtFreezingSaExact(Sa, P, 0.0);
      double TSa   = calcTFreezingSaExact(Sa, P, 0.0);
      double Deriv = HFreeze - HIce -
                     Sa * (HSa + HCt * CtSa + W * CpIce * TSa / (1.0 - W));

      for (int I = 0; I < 3; ++I) {
         if (I > 0) {
            CtFreeze = calcCtFreezingExact(Sa, P, 0.0);
            HFreeze  = calcEnthalpyCtExact(Sa, CtFreeze, P);
            TFreeze  = calcTFreezingExact(Sa, P, 0.0);
            HIce     = calcEnthalpyIce(TFreeze, P);
         }
         const double Func = HBulk - (1.0 - W) * HFreeze - W * HIce;
         const double Old  = W;
         W                 = Old - Func / Deriv;
         const double Mean = 0.5 * (W + Old);
         if (Mean > 0.9) {
            SaFinal = CtFinal = WIceFinal = GswInvalidValue;
            return;
         }

         Sa       = SaBulk / (1.0 - Mean);
         CtFreeze = calcCtFreezingExact(Sa, P, 0.0);
         HFreeze  = calcEnthalpyCtExact(Sa, CtFreeze, P);
         TFreeze  = calcTFreezingExact(Sa, P, 0.0);
         HIce     = calcEnthalpyIce(TFreeze, P);
         CpIce    = calcCpIce(TFreeze, P);
         calcEnthalpyCtDerivativesExact(Sa, CtFreeze, P, HSa, HCt);
         CtSa  = calcCtFreezingSaExact(Sa, P, 0.0);
         TSa   = calcTFreezingSaExact(Sa, P, 0.0);
         Deriv = HFreeze - HIce -
                 Sa * (HSa + HCt * CtSa + Mean * CpIce * TSa / (1.0 - Mean));
         W     = Old - Func / Deriv;
         if (W > 0.9) {
            SaFinal = CtFinal = WIceFinal = GswInvalidValue;
            return;
         }
         Sa = SaBulk / (1.0 - W);
      }

      SaFinal   = Sa;
      CtFinal   = calcCtFreezingExact(Sa, P, 0.0);
      WIceFinal = W;
      if (WIceFinal < 0.0) {
         SaFinal   = SaBulk;
         CtFinal   = calcCtFromEnthalpyExact(SaBulk, HBulk, P);
         WIceFinal = 0.0;
      }
   }

   /// Exact equilibrium after ice melts into seawater; pressure is in Pa.
   static KOKKOS_FUNCTION void
   calcMeltingIceIntoSeawater(double Sa, double Ct, double P, double WIce,
                              double TIce, double &SaFinal, double &CtFinal,
                              double &WIceFinal) {
      if (Ct < calcCtFreezingExact(Sa, P, 0.0) ||
          TIce > calcTFreezingExact(0.0, P, 0.0) - 1e-6) {
         SaFinal = CtFinal = WIceFinal = GswInvalidValue;
         return;
      }
      const double SaBulk = (1.0 - WIce) * Sa;
      const double HBulk  = (1.0 - WIce) * calcEnthalpyCtExact(Sa, Ct, P) +
                            WIce * calcEnthalpyIce(TIce, P);
      calcFrazilPropertiesExact(SaBulk, HBulk, P, SaFinal, CtFinal, WIceFinal);
      if (SaFinal > GswErrorLimit)
         SaFinal = CtFinal = WIceFinal = GswInvalidValue;
   }

 private:
   static KOKKOS_FUNCTION double calcGibbsSaltPart(double Sa, double T,
                                                   double P) {
      const double X = Kokkos::sqrt(GswSfac * Sa);
      const double Y = T * 0.025;
      const double Z = P * 1.0e-8;
      const double G =
          8645.36753595126 +
          Z * (-6620.98308089678 +
               Z * (769.588305957198 +
                    Z * (-193.0648640214916 +
                         (31.6816345533648 - 5.24960313181984 * Z) * Z))) +
          X * (-7296.43987145382 +
               X * (8103.20462414788 +
                    Y * (2175.341332000392 +
                         Y * (-274.2290036817964 +
                              Y * (197.4670779425016 +
                                   Y * (-68.5590309679152 +
                                        9.98788038278032 * Y))) -
                         90.6734234051316 * Z) +
                    X * (-5458.34205214835 - 980.14153344888 * Y +
                         X * (2247.60742726704 - 340.1237483177863 * X +
                              220.542973797483 * Y) +
                         180.142097805543 * Z) +
                    Z * (-219.1676534131548 +
                         (-16.32775915649044 - 120.7020447884644 * Z) * Z)) +
               Z * (598.378809221703 +
                    Z * (-156.8822727844005 +
                         (204.1334828179377 - 10.23755797323846 * Z) * Z)) +
               Y * (-1480.222530425046 +
                    Z * (-525.876123559641 +
                         (249.57717834054571 - 88.449193048287 * Z) * Z) +
                    Y * (-129.1994027934126 +
                         Z * (1149.174198007428 +
                              Z * (-162.5751787551336 + 76.9195462169742 * Z)) +
                         Y * (-30.0682112585625 - 1380.9597954037708 * Z +
                              Y * (2.626801985426835 +
                                   703.695562834065 * Z))))) +
          Y * (1187.3715515697959 +
               Z * (1458.233059470092 +
                    Z * (-687.913805923122 +
                         Z * (249.375342232496 +
                              Z * (-63.313928772146 +
                                   14.09317606630898 * Z)))) +
               Y * (1760.062705994408 +
                    Y * (-450.535298526802 +
                         Y * (182.8520895502518 +
                              Y * (-43.3206481750622 + 4.26033941694366 * Y) +
                              Z * (-595.457483974374 +
                                   (149.452282277512 - 72.9745838003176 * Z) *
                                       Z)) +
                         Z * (1388.489628266536 +
                              Z * (-409.779283929806 +
                                   (227.123395681188 - 22.2565468652826 * Z) *
                                       Z))) +
                    Z * (-1721.528607567954 +
                         Z * (674.819060538734 +
                              Z * (-356.629112415276 +
                                   (88.4080716616 - 15.84003094423364 * Z) *
                                       Z)))));
      return 0.5 * GswSfac * G;
   }

   static KOKKOS_FUNCTION double calcGibbsSaltTPart(double Sa, double T,
                                                    double P) {
      const double X = Kokkos::sqrt(GswSfac * Sa);
      const double Y = T * 0.025;
      const double Z = P * 1.0e-8;
      const double G =
          1187.3715515697959 +
          Z * (1458.233059470092 +
               Z * (-687.913805923122 +
                    Z * (249.375342232496 +
                         Z * (-63.313928772146 + 14.09317606630898 * Z)))) +
          X * (-1480.222530425046 +
               X * (2175.341332000392 +
                    X * (-980.14153344888 + 220.542973797483 * X) +
                    Y * (-548.4580073635929 +
                         Y * (592.4012338275047 + Y * (-274.2361238716608 +
                                                       49.9394019139016 * Y))) -
                    90.6734234051316 * Z) +
               Z * (-525.876123559641 +
                    (249.57717834054571 - 88.449193048287 * Z) * Z) +
               Y * (-258.3988055868252 +
                    Z * (2298.348396014856 +
                         Z * (-325.1503575102672 + 153.8390924339484 * Z)) +
                    Y * (-90.2046337756875 - 4142.8793862113125 * Z +
                         Y * (10.50720794170734 + 2814.78225133626 * Z)))) +
          Y * (3520.125411988816 +
               Y * (-1351.605895580406 +
                    Y * (731.4083582010072 +
                         Y * (-216.60324087531103 + 25.56203650166196 * Y) +
                         Z * (-2381.829935897496 +
                              (597.809129110048 - 291.8983352012704 * Z) * Z)) +
                    Z * (4165.4688847996085 +
                         Z * (-1229.337851789418 +
                              (681.370187043564 - 66.7696405958478 * Z) * Z))) +
               Z * (-3443.057215135908 +
                    Z * (1349.638121077468 +
                         Z * (-713.258224830552 +
                              (176.8161433232 - 31.68006188846728 * Z) * Z))));
      return 0.5 * GswSfac * 0.025 * G;
   }

   /// Initial-guess polynomial for the T <-> pt0 shift (as in gsw_pt0_from_t),
   /// with S1 = Sa/GswUps, temperature T [degC] and sea pressure Pdbar [dbar]
   static KOKKOS_FUNCTION double calcPtShiftPoly(double S1, double T,
                                                 double Pdbar) {
      return 8.65483913395442e-6 - S1 * 1.41636299744881e-6 -
             Pdbar * 7.38286467135737e-9 +
             T * (-8.38241357039698e-6 + S1 * 2.83933368585534e-8 +
                  T * 1.77803965218656e-8 + Pdbar * 1.71155619208233e-10);
   }

   /// Pure-water part of the TEOS-10 seawater Gibbs function (g03 in GSW),
   /// in reduced temperature Y = T/40 and pressure Z = p[Pa]/1e8
   static KOKKOS_FUNCTION double calcGibbsPureWater(double Y, double Z) {
      return 101.342743139674 +
             Z * (100015.695367145 +
                  Z * (-2544.5765420363 +
                       Z * (284.517778446287 +
                            Z * (-33.3146754253611 +
                                 (4.20263108803084 - 0.546428511471039 * Z) *
                                     Z)))) +
             Y * (5.90578347909402 +
                  Z * (-270.983805184062 +
                       Z * (776.153611613101 +
                            Z * (-196.51255088122 +
                                 (28.9796526294175 - 2.13290083518327 * Z) *
                                     Z))) +
                  Y * (-12357.785933039 +
                       Z * (1455.0364540468 +
                            Z * (-756.558385769359 +
                                 Z * (273.479662323528 +
                                      Z * (-55.5604063817218 +
                                           4.34420671917197 * Z)))) +
                       Y * (736.741204151612 +
                            Z * (-672.50778314507 +
                                 Z * (499.360390819152 +
                                      Z * (-239.545330654412 +
                                           (48.8012518593872 -
                                            1.66307106208905 * Z) *
                                               Z))) +
                            Y * (-148.185936433658 +
                                 Z * (397.968445406972 +
                                      Z * (-301.815380621876 +
                                           (152.196371733841 -
                                            26.3748377232802 * Z) *
                                               Z)) +
                                 Y * (58.0259125842571 +
                                      Z * (-194.618310617595 +
                                           Z * (120.520654902025 +
                                                Z * (-55.2723052340152 +
                                                     6.48190668077221 * Z))) +
                                      Y * (-18.9843846514172 +
                                           Y * (3.05081646487967 -
                                                9.63108119393062 * Z) +
                                           Z * (63.5113936641785 +
                                                Z * (-22.2897317140459 +
                                                     8.17060541818112 *
                                                         Z))))))));
   }

   /// Y derivative of calcGibbsPureWater (unscaled)
   static KOKKOS_FUNCTION double calcGibbsPureWaterT(double Y, double Z) {
      return 5.90578347909402 +
             Z * (-270.983805184062 +
                  Z * (776.153611613101 +
                       Z * (-196.51255088122 +
                            (28.9796526294175 - 2.13290083518327 * Z) * Z))) +
             Y * (-24715.571866078 +
                  Z * (2910.0729080936 +
                       Z * (-1513.116771538718 +
                            Z * (546.959324647056 +
                                 Z * (-111.1208127634436 +
                                      8.68841343834394 * Z)))) +
                  Y * (2210.2236124548363 +
                       Z * (-2017.52334943521 +
                            Z * (1498.081172457456 +
                                 Z * (-718.6359919632359 +
                                      (146.4037555781616 -
                                       4.9892131862671505 * Z) *
                                          Z))) +
                       Y * (-592.743745734632 +
                            Z * (1591.873781627888 +
                                 Z * (-1207.261522487504 +
                                      (608.785486935364 -
                                       105.4993508931208 * Z) *
                                          Z)) +
                            Y * (290.12956292128547 +
                                 Z * (-973.091553087975 +
                                      Z * (602.603274510125 +
                                           Z * (-276.361526170076 +
                                                32.40953340386105 * Z))) +
                                 Y * (-113.90630790850321 +
                                      Y * (21.35571525415769 -
                                           67.41756835751434 * Z) +
                                      Z * (381.06836198507096 +
                                           Z * (-133.7383902842754 +
                                                49.023632509086724 * Z)))))));
   }

   static KOKKOS_FUNCTION void
   calcGibbsEnergyAndT(double Sa, double T, double P, double &G, double &GT) {
      const double X2 = GswSfac * Sa;
      const double X  = Kokkos::sqrt(X2);
      const double Y  = T * 0.025;
      const double Z  = P * 1.0e-8;
      double G03      = calcGibbsPureWater(Y, Z);
      double G08 =
          X2 *
          (1416.27648484197 +
           Z * (-3310.49154044839 +
                Z * (384.794152978599 +
                     Z * (-96.5324320107458 +
                          (15.8408172766824 - 2.62480156590992 * Z) * Z))) +
           X * (-2432.14662381794 +
                X * (2025.80115603697 +
                     Y * (543.835333000098 +
                          Y * (-68.5572509204491 +
                               Y * (49.3667694856254 +
                                    Y * (-17.1397577419788 +
                                         2.49697009569508 * Y))) -
                          22.6683558512829 * Z) +
                     X * (-1091.66841042967 - 196.028306689776 * Y +
                          X * (374.60123787784 - 48.5891069025409 * X +
                               36.7571622995805 * Y) +
                          36.0284195611086 * Z) +
                     Z * (-54.7919133532887 +
                          (-4.08193978912261 - 30.1755111971161 * Z) * Z)) +
                Z * (199.459603073901 +
                     Z * (-52.2940909281335 +
                          (68.0444942726459 - 3.41251932441282 * Z) * Z)) +
                Y * (-493.407510141682 +
                     Z * (-175.292041186547 +
                          (83.1923927801819 - 29.483064349429 * Z) * Z) +
                     Y * (-43.0664675978042 +
                          Z * (383.058066002476 +
                               Z * (-54.1917262517112 + 25.6398487389914 * Z)) +
                          Y * (-10.0227370861875 - 460.319931801257 * Z +
                               Y * (0.875600661808945 +
                                    234.565187611355 * Z))))) +
           Y * (168.072408311545 +
                Z * (729.116529735046 +
                     Z * (-343.956902961561 +
                          Z * (124.687671116248 +
                               Z * (-31.656964386073 +
                                    7.04658803315449 * Z)))) +
                Y * (880.031352997204 +
                     Y * (-225.267649263401 +
                          Y * (91.4260447751259 +
                               Y * (-21.6603240875311 + 2.13016970847183 * Y) +
                               Z * (-297.728741987187 +
                                    (74.726141138756 - 36.4872919001588 * Z) *
                                        Z)) +
                          Z * (694.244814133268 +
                               Z * (-204.889641964903 +
                                    (113.561697840594 - 11.1282734326413 * Z) *
                                        Z))) +
                     Z * (-860.764303783977 +
                          Z * (337.409530269367 +
                               Z * (-178.314556207638 +
                                    (44.2040358308 - 7.92001547211682 * Z) *
                                        Z))))));
      if (Sa > 0.0)
         G08 += X2 * (5812.81456626732 + 851.226734946706 * Y) * Kokkos::log(X);
      G = G03 + G08;

      G03 = calcGibbsPureWaterT(Y, Z);
      G08 =
          X2 *
          (168.072408311545 +
           Z * (729.116529735046 +
                Z * (-343.956902961561 +
                     Z * (124.687671116248 +
                          Z * (-31.656964386073 + 7.04658803315449 * Z)))) +
           X * (-493.407510141682 +
                X * (543.835333000098 +
                     X * (-196.028306689776 + 36.7571622995805 * X) +
                     Y * (-137.1145018408982 +
                          Y * (148.10030845687618 +
                               Y * (-68.5590309679152 +
                                    12.4848504784754 * Y))) -
                     22.6683558512829 * Z) +
                Z * (-175.292041186547 +
                     (83.1923927801819 - 29.483064349429 * Z) * Z) +
                Y * (-86.1329351956084 +
                     Z * (766.116132004952 +
                          Z * (-108.3834525034224 + 51.2796974779828 * Z)) +
                     Y * (-30.0682112585625 - 1380.9597954037708 * Z +
                          Y * (3.50240264723578 + 938.26075044542 * Z)))) +
           Y * (1760.062705994408 +
                Y * (-675.802947790203 +
                     Y * (365.7041791005036 +
                          Y * (-108.30162043765552 + 12.78101825083098 * Y) +
                          Z * (-1190.914967948748 +
                               (298.904564555024 - 145.9491676006352 * Z) *
                                   Z)) +
                     Z * (2082.7344423998043 +
                          Z * (-614.668925894709 +
                               (340.685093521782 - 33.3848202979239 * Z) *
                                   Z))) +
                Z * (-1721.528607567954 +
                     Z * (674.819060538734 +
                          Z * (-356.629112415276 +
                               (88.4080716616 - 15.84003094423364 * Z) * Z)))));
      if (Sa > 0.0)
         G08 += 851.226734946706 * X2 * Kokkos::log(X);
      GT = (G03 + G08) * 0.025;
   }

   static KOKKOS_FUNCTION double calcEntropyPartZero(double Sa, double Pt) {
      const double X2 = GswSfac * Sa;
      const double X  = Kokkos::sqrt(X2);
      const double Y  = Pt * 0.025;
      const double G03 =
          Y *
          (-24715.571866078 +
           Y * (2210.2236124548363 +
                Y * (-592.743745734632 +
                     Y * (290.12956292128547 +
                          Y * (-113.90630790850321 + Y * 21.35571525415769)))));
      const double G08 =
          X2 *
          (X * (X * (Y *
                     (-137.1145018408982 +
                      Y * (148.10030845687618 +
                           Y * (-68.5590309679152 + 12.4848504784754 * Y)))) +
                Y * (-86.1329351956084 +
                     Y * (-30.0682112585625 + Y * 3.50240264723578))) +
           Y * (1760.062705994408 +
                Y * (-675.802947790203 +
                     Y * (365.7041791005036 +
                          Y * (-108.30162043765552 + 12.78101825083098 * Y)))));
      return -(G03 + G08) * 0.025;
   }

   static KOKKOS_FUNCTION double calcEntropyPart(double Sa, double T,
                                                 double P) {
      const double X2 = GswSfac * Sa;
      const double X  = Kokkos::sqrt(X2);
      const double Y  = T * 0.025;
      const double Z  = P * 1.0e-8;
      const double G03 =
          Z * (-270.983805184062 +
               Z * (776.153611613101 +
                    Z * (-196.51255088122 +
                         (28.9796526294175 - 2.13290083518327 * Z) * Z))) +
          Y * (-24715.571866078 +
               Z * (2910.0729080936 +
                    Z * (-1513.116771538718 +
                         Z * (546.959324647056 + Z * (-111.1208127634436 +
                                                      8.68841343834394 * Z)))) +
               Y * (2210.2236124548363 +
                    Z * (-2017.52334943521 +
                         Z * (1498.081172457456 +
                              Z * (-718.6359919632359 +
                                   (146.4037555781616 -
                                    4.9892131862671505 * Z) *
                                       Z))) +
                    Y * (-592.743745734632 +
                         Z * (1591.873781627888 +
                              Z * (-1207.261522487504 +
                                   (608.785486935364 - 105.4993508931208 * Z) *
                                       Z)) +
                         Y * (290.12956292128547 +
                              Z * (-973.091553087975 +
                                   Z * (602.603274510125 +
                                        Z * (-276.361526170076 +
                                             32.40953340386105 * Z))) +
                              Y * (-113.90630790850321 +
                                   Y * (21.35571525415769 -
                                        67.41756835751434 * Z) +
                                   Z * (381.06836198507096 +
                                        Z * (-133.7383902842754 +
                                             49.023632509086724 * Z)))))));
      const double G08 =
          X2 *
          (Z * (729.116529735046 +
                Z * (-343.956902961561 +
                     Z * (124.687671116248 +
                          Z * (-31.656964386073 + 7.04658803315449 * Z)))) +
           X * (X * (Y * (-137.1145018408982 +
                          Y * (148.10030845687618 +
                               Y * (-68.5590309679152 +
                                    12.4848504784754 * Y))) -
                     22.6683558512829 * Z) +
                Z * (-175.292041186547 +
                     (83.1923927801819 - 29.483064349429 * Z) * Z) +
                Y * (-86.1329351956084 +
                     Z * (766.116132004952 +
                          Z * (-108.3834525034224 + 51.2796974779828 * Z)) +
                     Y * (-30.0682112585625 - 1380.9597954037708 * Z +
                          Y * (3.50240264723578 + 938.26075044542 * Z)))) +
           Y * (1760.062705994408 +
                Y * (-675.802947790203 +
                     Y * (365.7041791005036 +
                          Y * (-108.30162043765552 + 12.78101825083098 * Y) +
                          Z * (-1190.914967948748 +
                               (298.904564555024 - 145.9491676006352 * Z) *
                                   Z)) +
                     Z * (2082.7344423998043 +
                          Z * (-614.668925894709 +
                               (340.685093521782 - 33.3848202979239 * Z) *
                                   Z))) +
                Z * (-1721.528607567954 +
                     Z * (674.819060538734 +
                          Z * (-356.629112415276 +
                               (88.4080716616 - 15.84003094423364 * Z) * Z)))));
      return -(G03 + G08) * 0.025;
   }

   static KOKKOS_FUNCTION double calcGibbsTemperature2(double Sa, double T,
                                                       double P) {
      const double X2 = GswSfac * Sa;
      const double X  = Kokkos::sqrt(X2);
      const double Y  = T * 0.025;
      const double Z  = P * 1.0e-8;
      const double G03 =
          -24715.571866078 +
          Z * (2910.0729080936 +
               Z * (-1513.116771538718 +
                    Z * (546.959324647056 +
                         Z * (-111.1208127634436 + 8.68841343834394 * Z)))) +
          Y * (4420.4472249096725 +
               Z * (-4035.04669887042 +
                    Z * (2996.162344914912 +
                         Z * (-1437.2719839264719 +
                              (292.8075111563232 - 9.978426372534301 * Z) *
                                  Z))) +
               Y * (-1778.231237203896 +
                    Z * (4775.621344883664 +
                         Z * (-3621.784567462512 +
                              (1826.356460806092 - 316.49805267936244 * Z) *
                                  Z)) +
                    Y * (1160.5182516851419 +
                         Z * (-3892.3662123519 +
                              Z * (2410.4130980405 +
                                   Z * (-1105.446104680304 +
                                        129.6381336154442 * Z))) +
                         Y * (-569.531539542516 +
                              Y * (128.13429152494615 -
                                   404.50541014508605 * Z) +
                              Z * (1905.341809925355 +
                                   Z * (-668.691951421377 +
                                        245.11816254543362 * Z))))));
      const double G08 =
          X2 *
          (1760.062705994408 +
           X * (-86.1329351956084 +
                X * (-137.1145018408982 +
                     Y * (296.20061691375236 +
                          Y * (-205.67709290374563 + 49.9394019139016 * Y))) +
                Z * (766.116132004952 +
                     Z * (-108.3834525034224 + 51.2796974779828 * Z)) +
                Y * (-60.136422517125 - 2761.9195908075417 * Z +
                     Y * (10.50720794170734 + 2814.78225133626 * Z))) +
           Y * (-1351.605895580406 +
                Y * (1097.1125373015109 +
                     Y * (-433.20648175062206 + 63.905091254154904 * Y) +
                     Z * (-3572.7449038462437 +
                          (896.713693665072 - 437.84750280190565 * Z) * Z)) +
                Z * (4165.4688847996085 +
                     Z * (-1229.337851789418 +
                          (681.370187043564 - 66.7696405958478 * Z) * Z))) +
           Z * (-1721.528607567954 +
                Z * (674.819060538734 +
                     Z * (-356.629112415276 +
                          (88.4080716616 - 15.84003094423364 * Z) * Z))));
      return (G03 + G08) * 0.000625;
   }

   static KOKKOS_FUNCTION double calcChemPotentialWater(double Sa, double T,
                                                        double P) {
      const double X2  = GswSfac * Sa;
      const double X   = Kokkos::sqrt(X2);
      const double Y   = T * 0.025;
      const double Z   = P * 1.0e-8;
      const double G03 = calcGibbsPureWater(Y, Z);
      const double G08 =
          X2 *
          (1416.27648484197 +
           X * (-2432.14662381794 +
                X * (2025.80115603697 +
                     Y * (543.835333000098 +
                          Y * (-68.5572509204491 +
                               Y * (49.3667694856254 +
                                    Y * (-17.1397577419788 +
                                         2.49697009569508 * Y))) -
                          22.6683558512829 * Z) +
                     X * (-1091.66841042967 - 196.028306689776 * Y +
                          X * (374.60123787784 - 48.5891069025409 * X +
                               36.7571622995805 * Y) +
                          36.0284195611086 * Z) +
                     Z * (-54.7919133532887 +
                          (-4.08193978912261 - 30.1755111971161 * Z) * Z)) +
                Z * (199.459603073901 +
                     Z * (-52.2940909281335 +
                          (68.0444942726459 - 3.41251932441282 * Z) * Z)) +
                Y * (-493.407510141682 +
                     Z * (-175.292041186547 +
                          (83.1923927801819 - 29.483064349429 * Z) * Z) +
                     Y * (-43.0664675978042 +
                          Z * (383.058066002476 +
                               Z * (-54.1917262517112 + 25.6398487389914 * Z)) +
                          Y * (-10.0227370861875 - 460.319931801257 * Z +
                               Y * (0.875600661808945 +
                                    234.565187611355 * Z))))) +
           Y * 168.072408311545);
      const double GSa =
          8645.36753595126 +
          X * (-7296.43987145382 +
               X * (8103.20462414788 +
                    Y * (2175.341332000392 +
                         Y * (-274.2290036817964 +
                              Y * (197.4670779425016 +
                                   Y * (-68.5590309679152 +
                                        9.98788038278032 * Y))) -
                         90.6734234051316 * Z) +
                    X * (-5458.34205214835 - 980.14153344888 * Y +
                         X * (2247.60742726704 - 340.1237483177863 * X +
                              220.542973797483 * Y) +
                         180.142097805543 * Z) +
                    Z * (-219.1676534131548 +
                         (-16.32775915649044 - 120.7020447884644 * Z) * Z)) +
               Z * (598.378809221703 +
                    Z * (-156.8822727844005 +
                         (204.1334828179377 - 10.23755797323846 * Z) * Z)) +
               Y * (-1480.222530425046 +
                    Z * (-525.876123559641 +
                         (249.57717834054571 - 88.449193048287 * Z) * Z) +
                    Y * (-129.1994027934126 +
                         Z * (1149.174198007428 +
                              Z * (-162.5751787551336 + 76.9195462169742 * Z)) +
                         Y * (-30.0682112585625 - 1380.9597954037708 * Z +
                              Y * (2.626801985426835 +
                                   703.695562834065 * Z))))) +
          Y * 1187.3715515697959;
      return 1.0e-3 * (G03 + G08 - 0.5 * X2 * GSa);
   }

   static KOKKOS_FUNCTION double
   calcChemPotentialWaterTDeriv(double Sa, double T, double P) {
      const double X2  = GswSfac * Sa;
      const double X   = Kokkos::sqrt(X2);
      const double Y   = T * 0.025;
      const double Z   = P * 1.0e-8;
      const double G03 = calcGibbsPureWaterT(Y, Z);
      const double G08 =
          X2 * (168.072408311545 +
                X * (-493.407510141682 +
                     X * (543.835333000098 +
                          X * (-196.028306689776 + 36.7571622995805 * X) +
                          Y * (-137.1145018408982 +
                               Y * (148.10030845687618 +
                                    Y * (-68.5590309679152 +
                                         12.4848504784754 * Y))) -
                          22.6683558512829 * Z) +
                     Z * (-175.292041186547 +
                          (83.1923927801819 - 29.483064349429 * Z) * Z) +
                     Y * (-86.1329351956084 +
                          Z * (766.116132004952 + Z * (-108.3834525034224 +
                                                       51.2796974779828 * Z)) +
                          Y * (-30.0682112585625 - 1380.9597954037708 * Z +
                               Y * (3.50240264723578 + 938.26075044542 * Z)))));
      const double GSa =
          1187.3715515697959 +
          X * (-1480.222530425046 +
               X * (2175.341332000392 +
                    X * (-980.14153344888 + 220.542973797483 * X) +
                    Y * (-548.4580073635929 +
                         Y * (592.4012338275047 + Y * (-274.2361238716608 +
                                                       49.9394019139016 * Y))) -
                    90.6734234051316 * Z) +
               Z * (-525.876123559641 +
                    (249.57717834054571 - 88.449193048287 * Z) * Z) +
               Y * (-258.3988055868252 +
                    Z * (2298.348396014856 +
                         Z * (-325.1503575102672 + 153.8390924339484 * Z)) +
                    Y * (-90.2046337756875 - 4142.8793862113125 * Z +
                         Y * (10.50720794170734 + 2814.78225133626 * Z))));
      return 1.0e-3 * ((G03 + G08) * 0.025 - 0.5 * GswSfac * 0.025 * Sa * GSa);
   }

   static constexpr int FreezingPolyCt = 0; ///< gsw_ct_freezing_poly
   static constexpr int FreezingPolyIce =
       1; ///< gsw_pot_enthalpy_ice_freezing_poly
   static constexpr int FreezingPolyT = 2; ///< initial gsw_t_freezing guess

   /// GSW 23-term freezing polynomial in S = Sa/100, X = sqrt(S) and
   /// Z = p[dbar]/1e4, for the coefficient set selected by Which. If SaDeriv
   /// is given, it returns the Sa derivative [per g/kg].
   template <int Which, typename Scalar>
   static KOKKOS_FUNCTION Scalar calcFreezingPoly(Scalar S, Scalar X, Scalar Z,
                                                  Scalar *SaDeriv = nullptr) {
      constexpr double CtCoeffs[] = {
          0.017947064327968736, -6.076099099929818,  4.883198653547851,
          -11.88081601230542,   13.34658511480257,   -8.722761043208607,
          2.082038908808201,    -7.389420998107497,  -2.110913185058476,
          0.2295491578006229,   -0.9891538123307282, -0.08987150128406496,
          0.3831132432071728,   1.054318231187074,   1.065556599652796,
          -0.7997496801694032,  0.3850133554097069,  -2.078616693017569,
          0.8756340772729538,   -2.079022768390933,  1.596435439942262,
          0.1338002171109174,   1.242891021876471};
      constexpr double IceCoeffs[] = {
          -3.333548730778702e5, -1.249490228128056e4, 0.891189273859881e4,
          -2.405994758887321e4, 3.217945710496395e4,  -2.374817375023954e4,
          0.651630522289954e4,  -2.034535061416256e4, -0.252580687014574e4,
          0.021290274388826e4,  0.315423710959628e3,  -0.239518382138314e3,
          0.379377450285737e3,  0.822414256564615e3,  -1.781443326566310e3,
          -0.160245473297112e3, -1.923856387576336e3, 2.522158744711316e3,
          0.268604113069031e3,  0.967023925992424e3,  -1.052684746354551e3,
          -0.184147500983788e3, -0.263384562367307e3};
      constexpr double TCoeffs[] = {0.002519,
                                    -5.946302841607319,
                                    4.136051661346983,
                                    -1.115150523403847e1,
                                    1.476878746184548e1,
                                    -1.088873263630961e1,
                                    2.961018839640730,
                                    -7.433320943962606,
                                    -1.561578562479883,
                                    4.073774363480365e-2,
                                    1.158414435887717e-2,
                                    -4.122639292422863e-1,
                                    -1.123186915628260e-1,
                                    5.715012685553502e-1,
                                    2.021682115652684e-1,
                                    4.140574258089767e-2,
                                    -6.034228641903586e-1,
                                    -1.205825928146808e-2,
                                    -2.812172968619369e-1,
                                    1.877244474023750e-2,
                                    -1.204395563789007e-1,
                                    2.349147739749606e-1,
                                    2.748444541144219e-3};
      const double *Coeffs       = Which == FreezingPolyIce ? IceCoeffs
                                   : Which == FreezingPolyT ? TCoeffs
                                                            : CtCoeffs;
      const auto C = [Coeffs](int K) { return Scalar(Coeffs[K]); };
      if (SaDeriv)
         *SaDeriv =
             (C(1) +
              X * (1.5 * C(2) +
                   X * (2.0 * C(3) +
                        X * (2.5 * C(4) + X * (3.0 * C(5) + 3.5 * C(6) * X)))) +
              Z * (C(10) +
                   X * (1.5 * C(11) +
                        X * (2.0 * C(13) +
                             X * (2.5 * C(16) +
                                  X * (3.0 * C(19) + 3.5 * C(22) * X)))) +
                   Z * (C(12) +
                        X * (1.5 * C(14) +
                             X * (2.0 * C(17) + 2.5 * C(20) * X)) +
                        Z * (C(15) + X * (1.5 * C(18) + 2.0 * C(21) * X))))) *
             1e-2;
      return C(0) +
             S * (C(1) +
                  X * (C(2) +
                       X * (C(3) + X * (C(4) + X * (C(5) + C(6) * X))))) +
             Z * (C(7) + Z * (C(8) + C(9) * Z)) +
             S * Z *
                 (C(10) + Z * (C(12) + Z * (C(15) + C(21) * S)) +
                  S * (C(13) + C(17) * Z + C(19) * S) +
                  X * (C(11) + Z * (C(14) + C(18) * Z) +
                       S * (C(16) + C(20) * Z + C(22) * S)));
   }

   /// GSW ct_freezing_poly (Ice = false) or pot_enthalpy_ice_freezing_poly
   /// (Ice = true) and their Sa derivatives, with sea pressure P in dbar.
   static KOKKOS_FUNCTION void calcFrazilFreezingPoly(double Sa, double P,
                                                      bool Ice, double &Value,
                                                      double &SaDeriv) {
      const double S = Sa * 1e-2;
      const double X = Kokkos::sqrt(S);
      const double Z = P * 1e-4;
      Value = Ice ? calcFreezingPoly<FreezingPolyIce>(S, X, Z, &SaDeriv)
                  : calcFreezingPoly<FreezingPolyCt>(S, X, Z, &SaDeriv);
   }

   using Complex = Kokkos::complex<double>;

   /// Ice Gibbs function scales (as in gsw_gibbs_ice): 1/Tt [1/K] and
   /// 1/Pt [1/Pa], with Tt and Pt the triple-point temperature and pressure
   static constexpr double IceRecTt = 3.660858105139845e-3;
   static constexpr double IceRecPt = 1.634903221903779e-3;

   /// Terms shared by the TEOS-10 ice Gibbs function and its derivatives:
   /// reduced temperature Tau, pressure part G0, and complex coefficients
   /// T1, T2, R1 and the pressure-dependent R2, from temperature T [degC] and
   /// reduced pressure Dzi (gauge pressure [Pa] times IceRecPt).
   static KOKKOS_FUNCTION void calcIceGibbsTerms(double T, double Dzi,
                                                 double &Tau, double &G0,
                                                 Complex &T1, Complex &T2,
                                                 Complex &R1, Complex &R2) {
      T1  = Complex(3.68017112855051e-2, 5.10878114959572e-2);
      T2  = Complex(3.37315741065416e-1, 3.35449415919309e-1);
      R1  = Complex(4.47050716285388e1, 6.56876847463481e1);
      R2  = Complex(-7.25974574329220e1, -7.81008427112870e1) +
            Dzi * (Complex(-5.57107698030123e-5, 4.64578634580806e-5) +
                   Complex(2.34801409215913e-11, -2.85651142904972e-11) * Dzi);
      Tau = (T + GswT0) * IceRecTt;
      G0  = -6.32020233335886e5 +
            Dzi * (6.55022213658955e-1 +
                   Dzi * (-1.89369929326131e-8 +
                          Dzi * (3.3974612327105304e-15 -
                                 5.564648690589909e-22 * Dzi)));
   }

   static KOKKOS_FUNCTION double calcGibbsIceTemperature(double T, double P,
                                                         bool Second) {
      double Tau, G0;
      Complex T1, T2, R1, R2;
      calcIceGibbsTerms(T, 1.0e4 * P * IceRecPt, Tau, G0, T1, T2, R1, R2);
      if (Second) {
         const Complex G =
             R1 * (1.0 / (T1 - Tau) + 1.0 / (T1 + Tau) - 2.0 / T1) +
             R2 * (1.0 / (T2 - Tau) + 1.0 / (T2 + Tau) - 2.0 / T2);
         return IceRecTt * G.real();
      }
      const Complex TauT1 = Tau / T1;
      const Complex TauT2 = Tau / T2;
      const Complex G =
          R1 * (Kokkos::log((1.0 + TauT1) / (1.0 - TauT1)) - 2.0 * TauT1) +
          R2 * (Kokkos::log((1.0 + TauT2) / (1.0 - TauT2)) - 2.0 * TauT2);
      return G.real();
   }

   static KOKKOS_FUNCTION double calcPtFromPotEnthalpyIcePolyDeriv(double H) {
      return 2.594351081876611e-3 +
             H * (3.530155620427630e-8 +
                  H * (2.330421169287162e-13 +
                       H * (8.139369017110120e-19 +
                            H * (1.610007265856420e-24 +
                                 H * (1.707103685781641e-30 +
                                      H * 7.658041152250651e-37)))));
   }

   Array1DI4 MinLayerCell;
   Array1DI4 MaxLayerCell;
};

/// Linear Equation of State
class LinearEos {
 public:
   /// Coefficients for LinearEos (overwritten by config file if set there)
   Real DRhodT  = -0.2;  ///< Thermal expansion coefficient (kg m^-3 degC^-1)
   Real DRhodS  = 0.8;   ///< Haline contraction coefficient (kg m^-3)
   Real RhoT0S0 = RhoFw; ///< Reference density (kg m^-3) at (T,S)=(0,0)

   /// constructor declaration
   LinearEos(const VertCoord *VCoord);

   //   The functor takes the full arrays of specific volume (inout),
   //   the team member and the cell index ICell, and the ocean tracers
   //   (conservative) temperature, and (absolute) salinity as inputs, and
   //   outputs the linear specific volume.
   KOKKOS_FUNCTION void operator()(Array2DReal SpecVol, const TeamMember &Team,
                                   I4 ICell, const Array2DReal &ConservTemp,
                                   const Array2DReal &AbsSalinity) const {

      const I4 KMin = MinLayerCell(ICell);
      const I4 KMax = MaxLayerCell(ICell);

      parallelForInner(
          Team, Range{KMin, KMax}, INNER_LAMBDA(int K) {
             SpecVol(ICell, K) =
                 1.0_Real / (RhoT0S0 + (DRhodT * ConservTemp(ICell, K) +
                                        DRhodS * AbsSalinity(ICell, K)));
          });
   }

   /// Calculate the linear specific volume and its three first derivatives
   /// over the active layers of a cell. With
   ///    SpecVol = 1 / (RhoT0S0 + DRhodT * Ct + DRhodS * Sa)
   /// the derivatives are -DRhodT * SpecVol^2 and -DRhodS * SpecVol^2, and
   /// the linear EOS has no pressure dependence at all.
   KOKKOS_FUNCTION void calcSpecVolAndDerivsOnCells(
       Array2DReal SpecVol, Array2DReal SpecVolDCt, Array2DReal SpecVolDSa,
       Array2DReal SpecVolDP, const TeamMember &Team, I4 ICell,
       const Array2DReal &ConservTemp, const Array2DReal &AbsSalinity) const {

      const I4 KMin = MinLayerCell(ICell);
      const I4 KMax = MaxLayerCell(ICell);

      parallelForInner(
          Team, Range{KMin, KMax}, INNER_LAMBDA(int K) {
             const Real Sv =
                 1.0_Real / (RhoT0S0 + (DRhodT * ConservTemp(ICell, K) +
                                        DRhodS * AbsSalinity(ICell, K)));

             SpecVol(ICell, K)    = Sv;
             SpecVolDCt(ICell, K) = -DRhodT * Math::pow<2>(Sv);
             SpecVolDSa(ICell, K) = -DRhodS * Math::pow<2>(Sv);
             SpecVolDP(ICell, K)  = 0.0_Real;
          });
   }

 private:
   Array1DI4 MinLayerCell;
   Array1DI4 MaxLayerCell;
};

/// Constant Equation of State
class ConstantEos {
 public:
   /// constructor declaration
   ConstantEos(const VertCoord *VCoord);

   //   The functor takes the full arrays of specific volume (inout), the team
   //   member and the cell index ICell, and returns a constant specific volume
   //   value for all active layers.
   KOKKOS_FUNCTION void operator()(Array2DReal SpecVol, const TeamMember &Team,
                                   I4 ICell, const Array2DReal &ConservTemp,
                                   const Array2DReal &AbsSalinity) const {

      const I4 KMin = MinLayerCell(ICell);
      const I4 KMax = MaxLayerCell(ICell);
      (void)ConservTemp;
      (void)AbsSalinity;

      parallelForInner(
          Team, Range{KMin, KMax},
          INNER_LAMBDA(int K) { SpecVol(ICell, K) = 1.0_Real / RhoSw; });
   }

   /// Calculate the constant specific volume and its three first derivatives
   /// over the active layers of a cell. The specific volume does not depend on
   /// temperature, salinity or pressure, so all three derivatives vanish.
   KOKKOS_FUNCTION void calcSpecVolAndDerivsOnCells(
       Array2DReal SpecVol, Array2DReal SpecVolDCt, Array2DReal SpecVolDSa,
       Array2DReal SpecVolDP, const TeamMember &Team, I4 ICell,
       const Array2DReal &ConservTemp, const Array2DReal &AbsSalinity) const {

      const I4 KMin = MinLayerCell(ICell);
      const I4 KMax = MaxLayerCell(ICell);
      (void)ConservTemp;
      (void)AbsSalinity;

      parallelForInner(
          Team, Range{KMin, KMax}, INNER_LAMBDA(int K) {
             SpecVol(ICell, K)    = 1.0_Real / RhoSw;
             SpecVolDCt(ICell, K) = 0.0_Real;
             SpecVolDSa(ICell, K) = 0.0_Real;
             SpecVolDP(ICell, K)  = 0.0_Real;
          });
   }

 private:
   Array1DI4 MinLayerCell;
   Array1DI4 MaxLayerCell;
};

/// Functor for calculating the squared Brunt-Vaisala frequency using TEOS-10
class Teos10BruntVaisalaFreqSq {
 public:
   /// Constructor for BruntVaisalaFreqSq
   Teos10BruntVaisalaFreqSq(const VertCoord *VCoord);

   //   The functor takes the full arrays of squared Brunt-Vaisala frequency
   //   (inout) the team member and the cell index ICell, and the ocean tracers
   //   (conservative) temperature, (absolute) salinity, relative pressure
   //   (gauge pressure, i.e., absolute pressure minus the standard
   //   atmosphere), and specific volume as inputs, and outputs the squared
   //   Brunt-Vaisala frequency.
   KOKKOS_FUNCTION void
   operator()(Array2DReal BruntVaisalaFreqSq, const TeamMember &Team, I4 ICell,
              const Array2DReal &ConservTemp, const Array2DReal &AbsSalinity,
              const Array2DReal &Pressure, const Array2DReal &SpecVol) const {

      // Compute at interior vertical interfaces only
      const I4 KMin = MinLayerCell(ICell) + 1;
      const I4 KMax = MaxLayerCell(ICell);

      parallelForInner(
          Team, Range{KMin, KMax}, INNER_LAMBDA(int K) {
             // Calculate squared Brunt-Vaisala frequency
             Real CtInt =
                 0.5_Real * (ConservTemp(ICell, K) + ConservTemp(ICell, K - 1));
             Real SaInt =
                 0.5_Real * (AbsSalinity(ICell, K) + AbsSalinity(ICell, K - 1));
             Real PInt =
                 0.5_Real * (Pressure(ICell, K) + Pressure(ICell, K - 1));
             Real SpInt =
                 0.5_Real * (SpecVol(ICell, K) + SpecVol(ICell, K - 1));
             Real AlphaInt = calcAlpha(SaInt, CtInt, PInt, SpInt);
             Real BetaInt  = calcBeta(SaInt, CtInt, PInt, SpInt);
             Real DSa      = AbsSalinity(ICell, K) - AbsSalinity(ICell, K - 1);
             Real DCt      = ConservTemp(ICell, K) - ConservTemp(ICell, K - 1);
             Real DP       = Pressure(ICell, K) - Pressure(ICell, K - 1);

             BruntVaisalaFreqSq(ICell, K) = Math::pow<2>(Gravity) *
                                            (BetaInt * DSa - AlphaInt * DCt) /
                                            (SpInt * DP);
          });
   }

   /// Calculate alpha (the thermal expansion coefficient) for the squared
   /// Brunt-Vaisala frequency. Alpha is the temperature derivative of the
   /// specific volume divided by the specific volume, so it is formed from the
   /// TEOS-10 derivative helpers rather than from a second copy of the same
   /// polynomial coefficients. P is relative pressure in Pa and Sp is the
   /// specific volume.
   ///
   /// The coefficients are assembled here rather than taken from the
   /// Eos::SpecVolDCt array because the two are not evaluated at the same
   /// state: this is called at the interface, with the temperature, salinity
   /// and pressure averaged from the two adjacent layers, while SpecVolDCt
   /// holds the derivative at the layer centers. Averaging the layer-center
   /// derivatives instead would be a different approximation and would change
   /// answers. The stored derivatives are also filled only when
   /// computeSpecVolAndDerivs is called, which the Brunt-Vaisala calculation
   /// cannot assume.
   static KOKKOS_FUNCTION Real calcAlpha(Real Sa, Real Ct, Real P, Real Sp) {

      Real DTtPCoeffs[5];

      const Real Ss = Math::sqrt((Sa + Teos10Eos::DeltaS) / Teos10Eos::SaNorm);
      const Real Tt = Ct / Teos10Eos::CtNorm;

      Teos10Eos::calcPCoeffsDTt(DTtPCoeffs, Ss, Tt);

      const Real Pp = Teos10Eos::calcNormPressure(P);
      return Teos10Eos::calcDeltaDeriv(DTtPCoeffs, Pp) /
             (Teos10Eos::CtNorm * Sp);
   }

   /// Calculate beta (the haline contraction coefficient) for the squared
   /// Brunt-Vaisala frequency. Beta is minus the salinity derivative of the
   /// specific volume divided by the specific volume. P is relative pressure
   /// in Pa and Sp is the specific volume. As for calcAlpha above, this is
   /// evaluated at the interface state and so cannot reuse the layer-center
   /// Eos::SpecVolDSa array.
   static KOKKOS_FUNCTION Real calcBeta(Real Sa, Real Ct, Real P, Real Sp) {

      Real DSsPCoeffs[5];

      const Real Ss = Math::sqrt((Sa + Teos10Eos::DeltaS) / Teos10Eos::SaNorm);
      const Real Tt = Ct / Teos10Eos::CtNorm;

      Teos10Eos::calcPCoeffsDSs(DSsPCoeffs, Ss, Tt);

      const Real Pp = Teos10Eos::calcNormPressure(P);
      return -0.5_Real * Teos10Eos::calcDeltaDeriv(DSsPCoeffs, Pp) /
             (Teos10Eos::SaNorm * Ss * Sp);
   }

 private:
   Array1DI4 MinLayerCell;
   Array1DI4 MaxLayerCell;
};

/// Linear squared Brunt-Vaisala frequency calculator
class LinearBruntVaisalaFreqSq {
 public:
   /// constructor declaration
   LinearBruntVaisalaFreqSq(const VertCoord *VCoord);

   //   The functor takes the full arrays of squared Brunt-Vaisala frequency
   //   (inout), the team member and the cell index ICell, and the specific
   //   volume and pseudo-thickness as inputs, and outputs the squared
   //   Brunt-Vaisala frequency.
   KOKKOS_FUNCTION void operator()(Array2DReal BruntVaisalaFreqSq,
                                   const TeamMember &Team, I4 ICell,
                                   const Array2DReal &SpecVol) const {

      // Compute at interior vertical interfaces only
      const I4 KMin = MinLayerCell(ICell) + 1;
      const I4 KMax = MaxLayerCell(ICell);

      parallelForInner(
          Team, Range{KMin, KMax}, INNER_LAMBDA(int K) {
             /// Calculate squared Brunt-Vaisala frequency at mid-point between
             /// K-1 and K Do not need to use displaced specific volume here
             /// since only the linear EOS is used with this BVF formulation.
             BruntVaisalaFreqSq(ICell, K) =
                 -(Gravity / RhoSw) *
                 ((1.0_Real / SpecVol(ICell, K - 1)) -
                  (1.0_Real / SpecVol(ICell, K))) /
                 (GeomZMid(ICell, K - 1) - GeomZMid(ICell, K));
          });
   }

 private:
   Array2DReal GeomZMid;
   Array1DI4 MinLayerCell;
   Array1DI4 MaxLayerCell;
};

/// Per-cell conversion between Absolute Salinity [g/kg] and Practical
/// Salinity [unitless] at the sea surface, following TEOS-10 (as in GSW's
/// gsw_sp_from_sa and gsw_sa_from_sp at zero sea pressure).
///
/// At a fixed location and pressure, TEOS-10 relates the two salinities by an
/// affine map: Sa = uPS (1 + SAAR) Sp in the open ocean, where SAAR is the
/// Absolute Salinity Anomaly Ratio from the TEOS-10 atlas, and a separate
/// affine relation in the Baltic Sea. Each cell therefore needs only a slope
/// and an offset, Sp = SpFromSaSlope * Sa + SpFromSaOffset. These are found
/// once on the host at initialization by calling the unmodified GSW-C
/// gsw_sp_from_sa at two salinities, so neither the SAAR atlas nor any GSW
/// code is needed on the device.
///
/// The SAAR atlas does not extend south of 86 S, so latitudes there are
/// clamped to 86 S (and to 90 N at the other end, against roundoff). On a
/// planar mesh, the conversion falls back to the constant Sp = Sa / Psu2Gpkg.
class SalinityConversion {
 public:
   /// Compute the per-cell coefficients for all cells of a mesh
   SalinityConversion(const HorzMesh *Mesh);

   /// Practical Salinity [unitless] from Absolute Salinity [g/kg] in a cell
   KOKKOS_FUNCTION Real calcSpFromSa(const I4 ICell, const Real Sa) const {
      return SpFromSaSlope(ICell) * Sa + SpFromSaOffset(ICell);
   }

   /// Absolute Salinity [g/kg] from Practical Salinity [unitless] in a cell
   KOKKOS_FUNCTION Real calcSaFromSp(const I4 ICell, const Real Sp) const {
      return (Sp - SpFromSaOffset(ICell)) / SpFromSaSlope(ICell);
   }

   /// Compute the slope [(g/kg)^-1] and offset [unitless] of the conversion
   /// at one location on the host, by calling GSW-C. Longitude and latitude
   /// are in radians, as in HorzMesh.
   static void calcCoeffs(const Real LonCell, const Real LatCell, Real &Slope,
                          Real &Offset);

   /// Latitude range [degrees] that GSW-C accepts: the TEOS-10 SAAR atlas
   /// does not extend south of 86 S, and the upper bound guards against a
   /// pole cell whose latitude rounds past 90 N in single precision
   static constexpr Real MinLatDeg = -86.0_Real;
   static constexpr Real MaxLatDeg = 90.0_Real;

   Array1DReal SpFromSaSlope;  ///< d(Sp)/d(Sa) per cell [(g/kg)^-1]
   Array1DReal SpFromSaOffset; ///< Sp at Sa = 0 per cell [unitless]
};

/// Class for Equation of State (EOS) calculations
class Eos {
 public:
   /// Get instance of Eos
   static Eos *getInstance();

   /// Destroy instance (frees Kokkos views)
   static void destroyInstance();

   EosType EosChoice;              ///< Current EOS type in use
   Array2DReal SpecVol;            ///< Specific volume field at level centers
   Array2DReal SpecVolDisplaced;   ///< Displaced specific volume field
   Array2DReal BruntVaisalaFreqSq; ///< Squared Brunt-Vaisala frequency field
   Array2DReal SpecVolDCt;         ///< d(SpecVol)/d(ConservTemp), per degC
   Array2DReal SpecVolDSa;         ///< d(SpecVol)/d(AbsSalinity), per (g/kg)
   Array2DReal SpecVolDP;          ///< d(SpecVol)/d(Pressure), per Pa
   Array1DReal DepthMeanSpecificVolume; ///< Depth-mean specific volume
   I8 NNegSalinity = 0; ///< Local negative-salinity count since last report

   /// Conversion between Absolute and Practical Salinity at the surface. It
   /// is independent of the EOS choice, since it defines what the salinity
   /// tracer means rather than how it enters the specific volume.
   SalinityConversion SalinityConv;

   std::string SpecVolFldName; ///< Field name for specific volume
   std::string
       SpecVolDisplacedFldName; ///< Field name for displaced specific volume
   std::string BruntVaisalaFreqSqFldName; ///< Field name for squared
                                          ///< Brunt-Vaisala frequency
   std::string SpecVolDCtFldName; ///< Field name for temperature derivative
   std::string SpecVolDSaFldName; ///< Field name for salinity derivative
   std::string SpecVolDPFldName;  ///< Field name for pressure derivative
   std::string DepthMeanSpecVolFldName; ///< Field name for depth-mean
                                        ///< specific volume
   std::string EosGroupName;            ///< EOS group name (for config)
   std::string Name;                    ///< Name of this EOS instance

   /// Compute specific volume for all cells/layers
   void computeSpecVol(const Array2DReal &ConservTemp,
                       const Array2DReal &AbsSalinity,
                       const Array2DReal &Pressure);

   /// Compute depth-integrated specific volume for all cells
   void computeDepthMeanSpecificVolume(
       const Array2DReal &PseudoThickness ///< [in] pseudo thickness
   );

   /// Compute displaced specific volume (for vertical displacement)
   void computeSpecVolDisp(const Array2DReal &ConservTemp,
                           const Array2DReal &AbsSalinity,
                           const Array2DReal &Pressure, I4 KDisp);

   /// Compute specific volume together with its first derivatives with respect
   /// to conservative temperature, absolute salinity and pressure, in a single
   /// pass over the equation of state. Pressure is the relative pressure in Pa
   /// and the derivatives are returned per degC, per (g/kg) and per Pa. The
   /// results are stored in the SpecVol, SpecVolDCt, SpecVolDSa and SpecVolDP
   /// members. Since SpecVol is computed here too, this replaces rather than
   /// accompanies a call to computeSpecVol.
   void computeSpecVolAndDerivs(const Array2DReal &ConservTemp,
                                const Array2DReal &AbsSalinity,
                                const Array2DReal &Pressure);

   /// Compute squared Brunt-Vaisala frequency for all cells/layers
   void computeBruntVaisalaFreqSq(const Array2DReal &ConservTemp,
                                  const Array2DReal &AbsSalinity,
                                  const Array2DReal &Pressure,
                                  const Array2DReal &SpecVol);

   /// Convert Conservative Temperature to potential temperature
   /// For TEOS-10, uses the TEOS-10 polynomial
   /// For other EOS choices, conservative temperature is equal to potential
   /// temperature
   KOKKOS_FUNCTION Real calcPtFromCt(const Real &Sa, const Real &Ct) const {
      if (EosChoice == EosType::Teos10Eos) {
         return ComputeSpecVolTeos10.calcPtFromCt(Sa, Ct);
      }
      return Ct;
   }

   /// Convert potential temperature to Conservative Temperature.
   /// For TEOS-10, uses the TEOS-10 polynomial
   /// For other EOS choices, potential temperature equals conservative
   /// temperature
   KOKKOS_FUNCTION Real calcCtFromPt(const Real &Sa, const Real &Pt) const {
      if (EosChoice == EosType::Teos10Eos) {
         return ComputeSpecVolTeos10.calcCtFromPt(Sa, Pt);
      }
      return Pt;
   }

   /// Get linear EOS density derivative with respect to temperature.
   Real getLinearDRhodT() const { return ComputeSpecVolLinear.DRhodT; }

   /// Get linear EOS density derivative with respect to salinity.
   Real getLinearDRhodS() const { return ComputeSpecVolLinear.DRhodS; }

   /// Calculate alpha (thermal expansion coefficient, per specific volume) for
   /// the given EOS choice. P is relative pressure in Pa and Sp is the
   /// specific volume. LinearDRhodT is only used for LinearEos.
   static KOKKOS_FUNCTION Real computeAlpha(EosType Choice, Real Sa, Real Ct,
                                            Real P, Real Sp,
                                            Real LinearDRhodT) {
      if (Choice == EosType::Teos10Eos) {
         return Teos10BruntVaisalaFreqSq::calcAlpha(Sa, Ct, P, Sp);
      }
      if (Choice == EosType::LinearEos) {
         return -LinearDRhodT * Sp;
      }
      // ConstantEos: specific volume does not depend on temperature
      return 0.0_Real;
   }

   /// Calculate beta (haline contraction coefficient, per specific volume) for
   /// the given EOS choice. P is relative pressure in Pa and Sp is the
   /// specific volume. LinearDRhodS is only used for LinearEos.
   static KOKKOS_FUNCTION Real computeBeta(EosType Choice, Real Sa, Real Ct,
                                           Real P, Real Sp, Real LinearDRhodS) {
      if (Choice == EosType::Teos10Eos) {
         return Teos10BruntVaisalaFreqSq::calcBeta(Sa, Ct, P, Sp);
      }
      if (Choice == EosType::LinearEos) {
         return LinearDRhodS * Sp;
      }
      // ConstantEos: specific volume does not depend on salinity
      return 0.0_Real;
   }

   /// Calculate freezing Conservative Temperature [degC] of seawater.
   /// For TEOS-10, uses the GSW gsw_ct_freezing_poly polynomial.
   /// For LinearEos, uses a simple linear salinity-dependent approximation.
   /// For ConstantEos, returns a constant approximate ocean freezing point.
   /// \param Choice EOS type
   /// \param Sa Absolute Salinity [g/kg]
   /// \param P Sea pressure [Pa] (absolute pressure minus the standard
   ///        atmosphere), as in Omega's pressure fields
   /// \param SaturationFract Saturation fraction of dissolved air [0-1]
   static KOKKOS_FUNCTION Real calcCtFreezing(EosType Choice, const Real Sa,
                                              const Real P,
                                              const Real SaturationFract) {
      if (Choice == EosType::Teos10Eos) {
         return Teos10Eos::calcCtFreezingTeos10(Sa, P, SaturationFract);
      }
      if (Choice == EosType::LinearEos) {
         // Linear salinity-dependent freezing point; coefficient -0.054
         // degC/PSU with absolute-to-practical salinity conversion (g/kg ->
         // PSU).
         constexpr Real Coeff = -0.054_Real;
         const Real SaPos     = Math::max(Sa, 0.0_Real);
         return Coeff * SaPos / Psu2Gpkg;
      }
      // ConstantEos: constant approximate ocean freezing point (degC)
      return -1.9_Real;
   }

   /// Initialize EOS from config and mesh
   static void init();

 private:
   /// Private constructor
   Eos(const std::string &Name, const HorzMesh *Mesh, const VertCoord *VCoord);

   /// Private destructor
   ~Eos();

   /// Instance pointer
   static Eos *Instance;

   /// Delete copy and move constructors and assignment operators
   Eos(const Eos &)            = delete;
   Eos &operator=(const Eos &) = delete;
   Eos(Eos &&)                 = delete;
   Eos &operator=(Eos &&)      = delete;

   const HorzMesh *Mesh;    ///< Horizontal mesh
   const VertCoord *VCoord; ///< Vertical coordinate

   Teos10Eos ComputeSpecVolTeos10;     ///< TEOS-10 specific volume calculator
   LinearEos ComputeSpecVolLinear;     ///< Linear specific volume calculator
   ConstantEos ComputeSpecVolConstant; ///< Constant specific volume calculator
   Teos10BruntVaisalaFreqSq
       ComputeBruntVaisalaFreqSqTeos10; ///< TEOS-10 squared Brunt-Vaisala
                                        ///< calculator
   LinearBruntVaisalaFreqSq
       ComputeBruntVaisalaFreqSqLinear; ///< Linear squared Brunt-Vaisala
                                        ///< calculator

   // Define fields and metadata
   void defineFields();

}; // End class Eos

} // namespace OMEGA
#endif
