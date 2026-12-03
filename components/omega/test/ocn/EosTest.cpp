//===-- Test driver for OMEGA GSW-C library -----------------------------*- C++
//-*-===/
//
/// \file
/// \brief Test driver for OMEGA GSW-C external library
///
/// This driver tests that the GSW-C library can be called
/// and returns expected value (as published in Roquet et al 2015)
//
//===-----------------------------------------------------------------------===/

#include "Eos.h"
#include "Config.h"
#include "DataTypes.h"
#include "Decomp.h"
#include "Dimension.h"
#include "Field.h"
#include "IO.h"
#include "IOStream.h"
#include "Logging.h"
#include "MachEnv.h"
#include "MathUtils.h"
#include "OceanTestCommon.h"
#include "OmegaKokkos.h"
#include "Pacer.h"
#include "mpi.h"

// added for debug
#include "AuxiliaryState.h"
#include "Field.h"
#include "Halo.h"
#include "HorzMesh.h"
#include "VertCoord.h"

#include <algorithm>
#include <cmath>
#include <gswteos-10.h>

using namespace OMEGA;

/// Test constants and expected values
constexpr int NVertLayers = 60;

/// Published values (TEOS-10 and linear) to test against
const Real TeosSVExpValue =
    0.0009732819628; // Expected value for TEOS-10 specific volume
const Real LinearExpValue =
    0.0009784735812133072; // Expected value for Linear specific volume
const Real ConstantExpValue =
    1.0_Real / RhoSw; // Expected value for constant specific volume
const Real TeosBVFExpValue =
    0.020913834194283325; // Expected value for TEOS-10 squared Brunt-Vaisala
                          // frequency
const Real LinearBVFExpValue =
    0.017382842633545097; // Expected value for Linear squared Brunt-Vaisala
                          // frequency
const Real GswBVFExpValue =
    0.02081197958166906; // Expected value from GSW-C library

/// Linear EOS coefficients, matching the Linear subsection of the Eos group in
/// the test configuration. The expected derivatives follow from
/// SpecVol = 1 / (RhoT0S0 + DRhodT * Ct + DRhodS * Sa).
const Real LinearDRhodT      = -0.2;
const Real LinearDRhodS      = 0.8;
const Real LinearDCtExpValue = -LinearDRhodT * LinearExpValue * LinearExpValue;
const Real LinearDSaExpValue = -LinearDRhodS * LinearExpValue * LinearExpValue;

/// Test input values
const Real Sa = 30.0;  // Absolute Salinity in g/kg
const Real Ct = 10.0;  // Conservative Temperature in degC
const Real P  = 1.0e7; // Pressure in Pa (1000 dbar)

const I4 KDisp  = 1;     // Displate parcel to K=1 for TEOS-10 eos
const Real RTol = 1e-10; // Relative tolerance for isApprox checks

/// States spanning the oceanographic range and its corners, used by the
/// specific volume derivative checks. The fresh end is included because that
/// is where the normalized salinity is smallest and the salinity derivative
/// worst conditioned, and the full pressure range because the reference
/// profile supplies almost all of the pressure derivative.
constexpr int NSaTest      = 6;
constexpr int NCtTest      = 6;
constexpr int NPTest       = 6;
const Real SaTest[NSaTest] = {0.0, 5.0, 20.0, 30.0, 35.0, 38.5}; // g/kg
const Real CtTest[NCtTest] = {-2.0, 0.0, 4.0, 10.0, 25.0, 35.0}; // degC
const Real PTest[NPTest]   = {0.0,   1.0e6, 1.0e7,
                              4.0e7, 8.0e7, 1.0e8}; // Pa (0 to 10000 dbar)

/// Relative tolerance for the specific volume derivative checks against the
/// GSW-C library. Omega and GSW-C evaluate the same polynomial in different
/// arrangements, so a few ulp of disagreement is expected; anything larger
/// than this means a term has been dropped or mis-scaled.
const Real DerivRTol = 1e-12;

/// The pressure derivative needs a looser tolerance, and the reason is on the
/// GSW-C side rather than ours. GSW-C evaluates its v_P from a table of
/// coefficients that have been pre-multiplied by their pressure exponents and
/// rounded, so its result departs from the exact derivative of the 75-term
/// polynomial by about 2e-12 relative at 10000 dbar, growing with pressure.
/// The Omega implementation differentiates the full-precision coefficients and
/// agrees with the exact derivative, evaluated in 60-digit arithmetic, to
/// around 1e-16. This tolerance therefore bounds GSW-C's rounding, not ours;
/// it is still far tighter than any real mistake would produce, and the
/// finite-difference check below pins the value independently.
const Real DerivDPRTol = 1e-10;

/// The temperature derivative passes through zero near the density maximum of
/// nearly fresh water, where a relative tolerance means nothing. This absolute
/// floor sits well above the roundoff of the polynomial sum that forms it
/// (terms of order 1e-5, so roundoff of order 1e-21) and far below any value
/// of physical interest (order 1e-7).
const Real DerivDCtATol = 1e-19;

/// Likewise for the thermal expansion coefficient, which is the temperature
/// derivative divided by the specific volume (order 1e-3).
const Real AlphaATol = 1e-16;

/// The initialization routine for Eos testing. It calls various
/// init routines, including the creation of the default decomposition.
void initEosTest(const std::string &mesh) {

   /// Initialize the Machine Environment class - this also creates
   /// the default MachEnv. Then retrieve the default environment and
   /// some needed data members.
   MachEnv::init(MPI_COMM_WORLD);
   MachEnv *DefEnv  = MachEnv::getDefault();
   MPI_Comm DefComm = DefEnv->getComm();

   /// Initialize logging
   initLogging(DefEnv);
   LOG_INFO("------ EOS Unit Tests ------");

   /// Open and read config file
   Config("Omega");
   Config::readAll("omega.yml");

   /// Initialize parallel IO
   IO::init(DefComm);

   /// Initialize decomposition
   Decomp::init(mesh);

   /// Initialize Halo
   Halo::init();

   /// Create dummy model clock
   Calendar::init("No Leap");
   TimeInstant StartTime(0, 1, 1, 0, 0, 0.0);
   TimeInterval TimeStep(1, TimeUnits::Hours);
   Clock ModelClockTmp(StartTime, TimeStep);
   Clock *ModelClock = &ModelClockTmp;

   /// Read horizontal mesh
   Field::init(ModelClock);
   IOStream::init(ModelClock);
   HorzMesh::init(ModelClock);

   /// Initialize vertical coordinate
   VertCoord::init(false);

   /// Initialize Eos
   Eos::init();

   /// Retrieve Eos
   Eos *DefEos = Eos::getInstance();
   if (!DefEos)
      ABORT_ERROR("EosTest: Eos retrieval FAIL");
}

/// Test Linear EOS calculation for all cells/layers
void testEosLinear() {
   /// Get mesh and coordinate info
   const auto Mesh     = HorzMesh::getDefault();
   const auto VCoord   = VertCoord::getDefault();
   VCoord->NVertLayers = NVertLayers;
   I4 NCellsSize       = Mesh->NCellsSize;
   /// Get Eos instance to test
   Eos *TestEos       = Eos::getInstance();
   TestEos->EosChoice = EosType::LinearEos;

   /// Create and fill ocean state arrays
   Array2DReal SArray = Array2DReal("SArray", NCellsSize, NVertLayers);
   Array2DReal TArray = Array2DReal("TArray", NCellsSize, NVertLayers);
   Array2DReal PArray = Array2DReal("PArray", NCellsSize, NVertLayers);
   /// Use Kokkos::deep_copy to fill the entire view with the ref value
   deepCopy(SArray, Sa);
   deepCopy(TArray, Ct);
   deepCopy(PArray, P);
   deepCopy(TestEos->SpecVol, 0.0);

   /// Compute specific volume
   TestEos->computeSpecVol(TArray, SArray, PArray);

   const auto &MinLayerCell = VCoord->MinLayerCell;
   const auto &MaxLayerCell = VCoord->MaxLayerCell;

   /// Check all array values against expected value
   int NumMismatches   = 0;
   Array2DReal SpecVol = TestEos->SpecVol;
   parallelReduceOuter(
       "CheckSpecVolMatrix-linear", {Mesh->NCellsAll},
       KOKKOS_LAMBDA(int ICell, const TeamMember &Team, int &OuterCount) {
          int NumMismatchesCol;
          const int KMin   = MinLayerCell(ICell);
          const int KMax   = MaxLayerCell(ICell);
          const int KRange = vertRange(KMin, KMax);
          parallelReduceInner(
              Team, KRange,
              INNER_LAMBDA(int KOff, int &InnerCount) {
                 const int K = KMin + KOff;
                 if (!Math::isApprox(SpecVol(ICell, K), LinearExpValue, RTol)) {
                    InnerCount++;
                 }
              },
              NumMismatchesCol);

          singleInner(Team, [&]() { OuterCount += NumMismatchesCol; });
       },
       NumMismatches);

   // If test fails, print bad values and abort
   if (NumMismatches != 0) {
      auto SpecVolH = createHostMirrorCopy(TestEos->SpecVol);
      for (int I = 0; I < Mesh->NCellsAll; ++I) {
         for (int K = 0; K < NVertLayers; ++K) {
            if (!Math::isApprox(SpecVolH(I, K), LinearExpValue, RTol))
               LOG_ERROR("EosTest: SpecVol Linear Bad Value: "
                         "SpecVol({},{}) = {}; Expected {}",
                         I, K, SpecVolH(I, K), LinearExpValue);
         }
      }
      ABORT_ERROR("EosTest: SpecVol Linear FAIL with {} bad values",
                  NumMismatches);
   }

   return;
}

/// Test Linear EOS calculation with vertical displacement
void testEosLinearDisplaced() {
   /// Get mesh and coord info
   const auto Mesh     = HorzMesh::getDefault();
   const auto VCoord   = VertCoord::getDefault();
   VCoord->NVertLayers = NVertLayers;
   I4 NCellsSize       = Mesh->NCellsSize;
   /// Get Eos instance to test
   Eos *TestEos       = Eos::getInstance();
   TestEos->EosChoice = EosType::LinearEos;

   /// Create and fill ocean state arrays
   Array2DReal SArray = Array2DReal("SArray", NCellsSize, NVertLayers);
   Array2DReal TArray = Array2DReal("TArray", NCellsSize, NVertLayers);
   Array2DReal PArray = Array2DReal("PArray", NCellsSize, NVertLayers);
   /// Use Kokkos::deep_copy to fill the entire view with the ref value
   deepCopy(SArray, Sa);
   deepCopy(TArray, Ct);
   deepCopy(PArray, P);
   deepCopy(TestEos->SpecVolDisplaced, 0.0);

   /// Compute displaced specific volume
   TestEos->computeSpecVolDisp(TArray, SArray, PArray, KDisp);

   const auto &MinLayerCell = VCoord->MinLayerCell;
   const auto &MaxLayerCell = VCoord->MaxLayerCell;

   /// Check all array values against expected value
   int NumMismatches            = 0;
   Array2DReal SpecVolDisplaced = TestEos->SpecVolDisplaced;
   parallelReduceOuter(
       "CheckSpecVolDispMatrix-linear", {Mesh->NCellsAll},
       KOKKOS_LAMBDA(int ICell, const TeamMember &Team, int &OuterCount) {
          int NumMismatchesCol;
          const int KMin   = MinLayerCell(ICell);
          const int KMax   = MaxLayerCell(ICell);
          const int KRange = vertRange(KMin, KMax);
          parallelReduceInner(
              Team, KRange,
              INNER_LAMBDA(int KOff, int &InnerCount) {
                 const int K = KMin + KOff;
                 if (!Math::isApprox(SpecVolDisplaced(ICell, K), LinearExpValue,
                                     RTol)) {
                    InnerCount++;
                 }
              },
              NumMismatchesCol);

          singleInner(Team, [&]() { OuterCount += NumMismatchesCol; });
       },
       NumMismatches);

   // If test fails, print bad values and abort
   if (NumMismatches != 0) {
      auto SpecVolDisplacedH = createHostMirrorCopy(SpecVolDisplaced);
      for (int I = 0; I < Mesh->NCellsAll; ++I) {
         for (int K = 0; K < NVertLayers; ++K) {
            if (!Math::isApprox(SpecVolDisplacedH(I, K), LinearExpValue, RTol))
               LOG_ERROR("EosTest: SpecVol Linear Displaced Bad Value: "
                         "SpecVol({},{}) = {}; Expected {}",
                         I, K, SpecVolDisplacedH(I, K), LinearExpValue);
         }
      }
      ABORT_ERROR("EosTest: Linear SpecVolDisp FAIL with {} bad values ",
                  NumMismatches);
   }

   return;
}

/// Test Constant EOS calculation for all cells/layers
void testEosConstant() {
   /// Get mesh and coordinate info
   const auto Mesh     = HorzMesh::getDefault();
   const auto VCoord   = VertCoord::getDefault();
   VCoord->NVertLayers = NVertLayers;
   I4 NCellsAll        = Mesh->NCellsAll;
   /// Get Eos instance to test
   Eos *TestEos       = Eos::getInstance();
   TestEos->EosChoice = EosType::ConstantEos;

   /// Create and fill ocean state arrays
   Array2DReal SArray = Array2DReal("SArray", NCellsAll, NVertLayers);
   Array2DReal TArray = Array2DReal("TArray", NCellsAll, NVertLayers);
   Array2DReal PArray = Array2DReal("PArray", NCellsAll, NVertLayers);
   deepCopy(SArray, Sa);
   deepCopy(TArray, Ct);
   deepCopy(PArray, P);
   deepCopy(TestEos->SpecVol, 0.0);

   /// Compute specific volume
   TestEos->computeSpecVol(TArray, SArray, PArray);

   const auto &MinLayerCell = VCoord->MinLayerCell;
   const auto &MaxLayerCell = VCoord->MaxLayerCell;

   /// Check all active layers against expected constant value
   int NumMismatches   = 0;
   Array2DReal SpecVol = TestEos->SpecVol;
   parallelReduceOuter(
       "CheckSpecVolMatrix-Constant", {Mesh->NCellsAll},
       KOKKOS_LAMBDA(int ICell, const TeamMember &Team, int &OuterCount) {
          int NumMismatchesCol;
          const int KMin   = MinLayerCell(ICell);
          const int KMax   = MaxLayerCell(ICell);
          const int KRange = vertRange(KMin, KMax);
          parallelReduceInner(
              Team, KRange,
              INNER_LAMBDA(int KOff, int &InnerCount) {
                 const int K = KMin + KOff;
                 if (!Math::isApprox(SpecVol(ICell, K), ConstantExpValue,
                                     RTol)) {
                    InnerCount++;
                 }
              },
              NumMismatchesCol);

          singleInner(Team, [&]() { OuterCount += NumMismatchesCol; });
       },
       NumMismatches);

   // If test fails, print bad values and abort
   if (NumMismatches != 0) {
      auto SpecVolH = createHostMirrorCopy(SpecVol);
      for (int I = 0; I < NCellsAll; ++I) {
         for (int K = 0; K < NVertLayers; ++K) {
            if (!Math::isApprox(SpecVolH(I, K), ConstantExpValue, RTol))
               LOG_ERROR("EosTest: SpecVol Constant Bad Value: "
                         "SpecVol({},{}) = {}; Expected {}",
                         I, K, SpecVolH(I, K), ConstantExpValue);
         }
      }
      ABORT_ERROR("EosTest: SpecVol Constant FAIL with {} bad values",
                  NumMismatches);
   }

   return;
}

/// Test depth-mean specific volume calculation
void testDepthMeanSpecificVolume() {
   const auto Mesh   = HorzMesh::getDefault();
   const auto VCoord = VertCoord::getDefault();
   Eos *TestEos      = Eos::getInstance();

   Array2DReal LayerThickness("LayerThickness", Mesh->NCellsSize,
                              VCoord->NVertLayers);

   deepCopy(TestEos->SpecVol, 2._Real);
   deepCopy(LayerThickness, 3._Real);
   deepCopy(TestEos->DepthMeanSpecificVolume, 0._Real);
   deepCopy(VCoord->SurfacePressure, 100._Real);
   deepCopy(VCoord->BottomGeomDepth, 500._Real);

   VCoord->computePressure(LayerThickness, VCoord->SurfacePressure);
   VCoord->computeGeomZHeight(LayerThickness, TestEos->SpecVol);

   TestEos->computeDepthMeanSpecificVolume(LayerThickness);

   auto DepthMeanSpecificVolumeH =
       createHostMirrorCopy(TestEos->DepthMeanSpecificVolume);

   int NumMismatches = 0;
   for (int ICell = 0; ICell < Mesh->NCellsAll; ++ICell) {
      const Real Expected = 2._Real;
      if (!Math::isApprox(DepthMeanSpecificVolumeH(ICell), Expected, RTol)) {
         LOG_ERROR("EosTest: DepthMeanSpecificVolume Bad Value: "
                   "DepthMeanSpecificVolume({}) = {}; Expected {}",
                   ICell, DepthMeanSpecificVolumeH(ICell), Expected);
         ++NumMismatches;
      }
   }

   if (NumMismatches != 0) {
      ABORT_ERROR("EosTest: DepthMeanSpecificVolume FAIL with {} bad values",
                  NumMismatches);
   }

   return;
}

/// Test linear squared Brunt-Vaisala frequency calculation for all cells/layers
void testBruntVaisalaFreqSqLinear() {
   /// Get mesh and coordinate info
   const auto Mesh     = HorzMesh::getDefault();
   const auto VCoord   = VertCoord::getDefault();
   VCoord->NVertLayers = NVertLayers;
   I4 NCellsSize       = Mesh->NCellsSize;
   /// Get Eos instance to test
   Eos *TestEos       = Eos::getInstance();
   TestEos->EosChoice = EosType::LinearEos;

   /// Create and fill ocean state arrays
   Array2DReal SArray = Array2DReal("SArray", NCellsSize, NVertLayers);
   Array2DReal TArray = Array2DReal("TArray", NCellsSize, NVertLayers);
   Array2DReal PArray = Array2DReal("PArray", NCellsSize, NVertLayers);
   /// Use deep copy to initialize results to zero
   deepCopy(TestEos->SpecVol, 0.0);
   deepCopy(TestEos->BruntVaisalaFreqSq, 0.0);

   // fill remaining entries with sample values that should lead to ref result
   // for K = 1.
   OMEGA_SCOPE(GeomZMid, VCoord->GeomZMid);
   parallelFor(
       "populateArrays", {Mesh->NCellsAll, NVertLayers},
       KOKKOS_LAMBDA(I4 ICell, I4 K) {
          if (K == 0) {
             GeomZMid(ICell, 0) = -992.1173890198451_Real;
             SArray(ICell, 0)   = Sa - 1.0_Real;
             TArray(ICell, 0)   = Ct + 15.0_Real;
             PArray(ICell, 0)   = P;
          } else if (K == 1) {
             GeomZMid(ICell, 1) = -993.1071379053125_Real;
             SArray(ICell, 1)   = Sa;
             TArray(ICell, 1)   = Ct + 10.0_Real;
             PArray(ICell, 1)   = P + 1.0_Real;
          } else if (K == 2) {
             GeomZMid(ICell, 2) = -994.0968821072275_Real;
             SArray(ICell, 2)   = Sa + 1.0_Real;
             TArray(ICell, 2)   = Ct + 5.0_Real;
             PArray(ICell, K)   = P + 2.0_Real;
          } else { // fill rest to valid junk to avoid NaNs or Inf
             GeomZMid(ICell, K) = -994.0968821072275_Real - 0.1_Real * K;
             SArray(ICell, K)   = Sa + 1.0_Real + 0.1_Real * K;
             TArray(ICell, K)   = Ct + 5.0_Real - 0.01_Real * K;
             PArray(ICell, K)   = P + 2.0_Real + 0.1_Real * K;
          }
       });

   /// Compute specific volume first
   TestEos->computeSpecVol(TArray, SArray, PArray);
   Array2DReal SpecVol = TestEos->SpecVol;

   /// Compute squared Brunt-Vaisala frequency
   TestEos->computeBruntVaisalaFreqSq(TArray, SArray, PArray, SpecVol);

   const auto &MinLayerCell = VCoord->MinLayerCell;
   const auto &MaxLayerCell = VCoord->MaxLayerCell;

   /// Check all array values against expected value
   int NumMismatches = 0;
   OMEGA_SCOPE(BruntVaisalaFreqSq, TestEos->BruntVaisalaFreqSq);
   parallelReduceOuter(
       "CheckBruntVaisalaSq-Linear", {Mesh->NCellsAll},
       KOKKOS_LAMBDA(int ICell, const TeamMember &Team, int &OuterCount) {
          int NumMismatchesCol;
          const int KMin   = MinLayerCell(ICell);
          const int KMax   = MaxLayerCell(ICell) + 1;
          const int KRange = vertRange(KMin, KMax);
          parallelReduceInner(
              Team, KRange,
              INNER_LAMBDA(int KOff, int &InnerCount) {
                 const int K = KMin + KOff;
                 if (K == 1 || K == 0) { // should be ref value
                    if (!Math::isApprox(BruntVaisalaFreqSq(ICell, K),
                                        LinearBVFExpValue, RTol))
                       InnerCount++;
                 } else { // just check for unreasonable values
                    if (BruntVaisalaFreqSq(ICell, K) == 0.0 or
                        Math::isnan(BruntVaisalaFreqSq(ICell, K)) or
                        Math::isinf(BruntVaisalaFreqSq(ICell, K)))
                       InnerCount++;
                 }
              },
              NumMismatchesCol);

          singleInner(Team, [&]() { OuterCount += NumMismatchesCol; });
       },
       NumMismatches);

   // If test fails, print bad values and abort
   if (NumMismatches != 0) {
      auto BruntVaisalaFreqSqH = createHostMirrorCopy(BruntVaisalaFreqSq);
      for (int I = 0; I < Mesh->NCellsAll; ++I) {
         // top layer should be ref value
         if (!Math::isApprox(BruntVaisalaFreqSqH(I, 0), LinearBVFExpValue,
                             RTol))
            LOG_ERROR("EosTest: Brunt-Vaisala Linear Bad Value: "
                      "BruntVaisala({},{}) = {}; Expected {}",
                      I, 0, BruntVaisalaFreqSqH(I, 0), LinearBVFExpValue);
         // K = 1 should be ref value
         if (!Math::isApprox(BruntVaisalaFreqSqH(I, 1), LinearBVFExpValue,
                             RTol))
            LOG_ERROR("EosTest: Brunt-Vaisala Linear Bad Value: "
                      "BruntVaisala({},{}) = {}; Expected {}",
                      I, 1, BruntVaisalaFreqSqH(I, 1), LinearBVFExpValue);
         // remaining values just check for other conditions
         for (int K = 2; K < NVertLayers + 1; ++K) {
            if (BruntVaisalaFreqSqH(I, K) == 0.0 or
                Math::isnan(BruntVaisalaFreqSqH(I, K)) or
                Math::isinf(BruntVaisalaFreqSqH(I, K)))
               LOG_ERROR("EosTest: Brunt-Vaisala Linear Bad Value: "
                         "BruntVaisala({},{}) = {}",
                         I, K, BruntVaisalaFreqSqH(I, K));
         }
      }
      ABORT_ERROR("EosTest: BruntVaisala Linear FAIL with {} bad values",
                  NumMismatches);
   }

   return;
}

/// Test TEOS-10 EOS calculation for all cells/layers
void testEosTeos10() {
   /// Get mesh and coordinate info
   const auto Mesh     = HorzMesh::getDefault();
   const auto VCoord   = VertCoord::getDefault();
   VCoord->NVertLayers = NVertLayers;
   I4 NCellsSize       = Mesh->NCellsSize;
   /// Get Eos instance to test
   Eos *TestEos       = Eos::getInstance();
   TestEos->EosChoice = EosType::Teos10Eos;

   /// Create and fill ocean state arrays
   Array2DReal SArray = Array2DReal("SArray", NCellsSize, NVertLayers);
   Array2DReal TArray = Array2DReal("TArray", NCellsSize, NVertLayers);
   Array2DReal PArray = Array2DReal("PArray", NCellsSize, NVertLayers);
   /// Use Kokkos::deep_copy to fill the entire view with the ref value
   deepCopy(SArray, Sa);
   deepCopy(TArray, Ct);
   deepCopy(PArray, P);
   deepCopy(TestEos->SpecVol, 0.0);

   /// Compute specific volume
   TestEos->computeSpecVol(TArray, SArray, PArray);

   const auto &MinLayerCell = VCoord->MinLayerCell;
   const auto &MaxLayerCell = VCoord->MaxLayerCell;

   /// Check all array values against expected value
   int NumMismatches   = 0;
   Array2DReal SpecVol = TestEos->SpecVol;
   parallelReduceOuter(
       "CheckSpecVolMatrix-Teos", {Mesh->NCellsAll},
       KOKKOS_LAMBDA(int ICell, const TeamMember &Team, int &OuterCount) {
          int NumMismatchesCol;
          const int KMin   = MinLayerCell(ICell);
          const int KMax   = MaxLayerCell(ICell);
          const int KRange = vertRange(KMin, KMax);
          parallelReduceInner(
              Team, KRange,
              INNER_LAMBDA(int KOff, int &InnerCount) {
                 const int K = KMin + KOff;
                 if (!Math::isApprox(SpecVol(ICell, K), TeosSVExpValue, RTol)) {
                    InnerCount++;
                 }
              },
              NumMismatchesCol);

          singleInner(Team, [&]() { OuterCount += NumMismatchesCol; });
       },
       NumMismatches);

   // If test fails, print bad values and abort
   if (NumMismatches != 0) {
      auto SpecVolH = createHostMirrorCopy(SpecVol);
      for (int I = 0; I < Mesh->NCellsAll; ++I) {
         for (int K = 0; K < NVertLayers; ++K) {
            if (!Math::isApprox(SpecVolH(I, K), LinearExpValue, RTol))
               LOG_ERROR("EosTest: SpecVol TEOS Bad Value: "
                         "SpecVol({},{}) = {}; Expected {}",
                         I, K, SpecVolH(I, K), LinearExpValue);
         }
      }
      ABORT_ERROR("EosTest: SpecVol TEOS FAIL with {} bad values",
                  NumMismatches);
   }

   return;
}

/// Test TEOS-10 EOS calculation with vertical displacement
void testEosTeos10Displaced() {
   /// Get mesh and coordinate info
   const auto Mesh     = HorzMesh::getDefault();
   const auto VCoord   = VertCoord::getDefault();
   VCoord->NVertLayers = NVertLayers;
   I4 NCellsSize       = Mesh->NCellsSize;
   /// Get Eos instance to test
   Eos *TestEos       = Eos::getInstance();
   TestEos->EosChoice = EosType::Teos10Eos;

   /// Create and fill ocean state arrays
   Array2DReal SArray = Array2DReal("SArray", NCellsSize, NVertLayers);
   Array2DReal TArray = Array2DReal("TArray", NCellsSize, NVertLayers);
   Array2DReal PArray = Array2DReal("PArray", NCellsSize, NVertLayers);
   /// Use Kokkos::deep_copy to fill the entire view with the ref value
   deepCopy(SArray, Sa);
   deepCopy(TArray, Ct);
   deepCopy(PArray, P);
   deepCopy(TestEos->SpecVolDisplaced, 0.0);

   /// Compute displaced specific volume
   TestEos->computeSpecVolDisp(TArray, SArray, PArray, KDisp);

   const auto &MinLayerCell = VCoord->MinLayerCell;
   const auto &MaxLayerCell = VCoord->MaxLayerCell;

   /// Check all array values against expected value
   int NumMismatches            = 0;
   Array2DReal SpecVolDisplaced = TestEos->SpecVolDisplaced;
   parallelReduceOuter(
       "CheckSpecVolDispMatrix-Teos", {Mesh->NCellsAll},
       KOKKOS_LAMBDA(int ICell, const TeamMember &Team, int &OuterCount) {
          int NumMismatchesCol;
          const int KMin   = MinLayerCell(ICell);
          const int KMax   = MaxLayerCell(ICell);
          const int KRange = vertRange(KMin, KMax);
          parallelReduceInner(
              Team, KRange,
              INNER_LAMBDA(int KOff, int &InnerCount) {
                 const int K = KMin + KOff;
                 if (!Math::isApprox(SpecVolDisplaced(ICell, K), TeosSVExpValue,
                                     RTol)) {
                    InnerCount++;
                 }
              },
              NumMismatchesCol);

          singleInner(Team, [&]() { OuterCount += NumMismatchesCol; });
       },
       NumMismatches);

   // If test fails, print bad values and abort
   if (NumMismatches != 0) {
      auto SpecVolDisplacedH = createHostMirrorCopy(SpecVolDisplaced);
      for (int I = 0; I < Mesh->NCellsAll; ++I) {
         for (int K = 0; K < NVertLayers; ++K) {
            if (!Math::isApprox(SpecVolDisplacedH(I, K), LinearExpValue, RTol))
               LOG_ERROR("EosTest: SpecVol Displaced TEOS Bad Value: "
                         "SpecVol({},{}) = {}; Expected {}",
                         I, K, SpecVolDisplacedH(I, K), LinearExpValue);
         }
      }
      ABORT_ERROR("EosTest: SpecVol Displaced TEOS FAIL with {} bad values",
                  NumMismatches);
   }

   return;
}

/// Test TEOS-10 squared Brunt-Vaisala frequency calculation for all cells/layer
void testBruntVaisalaFreqSqTeos10() {
   /// Get mesh and coordinate info
   const auto Mesh     = HorzMesh::getDefault();
   const auto VCoord   = VertCoord::getDefault();
   VCoord->NVertLayers = NVertLayers;
   I4 NCellsSize       = Mesh->NCellsSize;
   /// Get Eos instance to test
   Eos *TestEos       = Eos::getInstance();
   TestEos->EosChoice = EosType::Teos10Eos;

   /// Create and fill ocean state arrays
   Array2DReal SArray = Array2DReal("SArray", NCellsSize, NVertLayers);
   Array2DReal TArray = Array2DReal("TArray", NCellsSize, NVertLayers);
   Array2DReal PArray = Array2DReal("PArray", NCellsSize, NVertLayers);
   /// Use deep copy to initialize results to zero
   deepCopy(TestEos->BruntVaisalaFreqSq, 0.0);
   deepCopy(TestEos->SpecVol, 0.0);

   /// Fill inputs with values that should lead to ref result for K=1
   OMEGA_SCOPE(GeomZMid, VCoord->GeomZMid);
   parallelFor(
       "populateArrays", {Mesh->NCellsAll, NVertLayers},
       KOKKOS_LAMBDA(I4 ICell, I4 K) {
          if (K == 0) {
             GeomZMid(ICell, 0) = -992.1173890198451_Real;
             SArray(ICell, 0)   = Sa - 1.0_Real;
             TArray(ICell, 0)   = Ct + 15.0_Real;
             PArray(ICell, 0)   = P;
          } else if (K == 1) {
             GeomZMid(ICell, 1) = -993.1071379053125_Real;
             SArray(ICell, 1)   = Sa;
             TArray(ICell, 1)   = Ct + 10.0_Real;
             PArray(ICell, 1)   = P + 1.0e4_Real;
          } else if (K == 2) {
             GeomZMid(ICell, 2) = -994.0968821072275_Real;
             SArray(ICell, 2)   = Sa + 1.0_Real;
             TArray(ICell, 2)   = Ct + 5.0_Real;
             PArray(ICell, K)   = P + 2.0e4_Real;
          } else { // fill rest with valid junk to avoid Nans and Inf
             GeomZMid(ICell, K) = -994.0968821072275_Real - 0.1_Real * K;
             SArray(ICell, K)   = Sa + 1.0_Real + 0.1_Real * K;
             TArray(ICell, K)   = Ct + 5.0_Real - 0.01_Real * K;
             PArray(ICell, K)   = P + 2.0e4_Real + 1.0e3_Real * K;
          }
       });

   /// Compute specific volume first
   TestEos->computeSpecVol(TArray, SArray, PArray);
   Array2DReal SpecVol = TestEos->SpecVol;

   /// Compute Brunt-Vaisala frequency
   TestEos->computeBruntVaisalaFreqSq(TArray, SArray, PArray, SpecVol);

   const auto &MinLayerCell = VCoord->MinLayerCell;
   const auto &MaxLayerCell = VCoord->MaxLayerCell;

   /// Check all array values against expected value
   int NumMismatches = 0;
   OMEGA_SCOPE(BruntVaisalaFreqSq, TestEos->BruntVaisalaFreqSq);
   parallelReduceOuter(
       "CheckSpecVolMatrix-Teos", {Mesh->NCellsAll},
       KOKKOS_LAMBDA(int ICell, const TeamMember &Team, int &OuterCount) {
          int NumMismatchesCol;
          const int KMin   = MinLayerCell(ICell);
          const int KMax   = MaxLayerCell(ICell) + 1;
          const int KRange = vertRange(KMin, KMax);
          parallelReduceInner(
              Team, KRange,
              INNER_LAMBDA(int KOff, int &InnerCount) {
                 const int K = KMin + KOff;
                 if (K == 1 || K == 0) { // should be ref value
                    if (!Math::isApprox(BruntVaisalaFreqSq(ICell, K),
                                        TeosBVFExpValue, RTol))
                       InnerCount++;
                 } else { // just check for unreasonable values
                    if (BruntVaisalaFreqSq(ICell, K) == 0.0 or
                        Math::isnan(BruntVaisalaFreqSq(ICell, K)) or
                        Math::isinf(BruntVaisalaFreqSq(ICell, K)))
                       InnerCount++;
                 }
              },
              NumMismatchesCol);

          singleInner(Team, [&]() { OuterCount += NumMismatchesCol; });
       },
       NumMismatches);

   // If test fails, print bad values and abort
   if (NumMismatches != 0) {
      auto BruntVaisalaFreqSqH = createHostMirrorCopy(BruntVaisalaFreqSq);
      for (int ICell = 0; ICell < Mesh->NCellsAll; ++ICell) {
         // top layer should be ref value
         if (!Math::isApprox(BruntVaisalaFreqSqH(ICell, 0), TeosBVFExpValue,
                             RTol))
            LOG_ERROR("EosTest: Brunt-Vaisala TEOS Bad Value: "
                      "BruntVaisala({},{}) = {}; Expected {}",
                      ICell, 0, BruntVaisalaFreqSqH(ICell, 0), TeosBVFExpValue);
         // K = 1 should be ref value
         if (!Math::isApprox(BruntVaisalaFreqSqH(ICell, 1), TeosBVFExpValue,
                             RTol))
            LOG_ERROR("EosTest: Brunt-Vaisala TEOS Bad Value: "
                      "BruntVaisala({},{}) = {}; Expected {}",
                      ICell, 1, BruntVaisalaFreqSqH(ICell, 1), TeosBVFExpValue);
         // remaining values just check for other conditions
         for (int K = 2; K < NVertLayers + 1; ++K) {
            if (BruntVaisalaFreqSqH(ICell, K) == 0.0 or
                Math::isnan(BruntVaisalaFreqSqH(ICell, K)) or
                Math::isinf(BruntVaisalaFreqSqH(ICell, K)))
               LOG_ERROR("EosTest: Brunt-Vaisala TEOS Bad Value: "
                         "BruntVaisala({},{}) = {}",
                         ICell, K, BruntVaisalaFreqSqH(ICell, K));
         }
      }
      ABORT_ERROR("EosTest: BruntVaisala TEOS FAIL with {} bad values",
                  NumMismatches);
   }

   return;
}

/// Test the array-level TEOS-10 specific volume derivatives over the mesh.
///
/// The state varies with depth rather than being uniform, so the check covers
/// a range of values. Expected values are obtained layer by layer from GSW-C.
///
/// This is a test of the plumbing, not of the polynomial. It runs
/// Eos::computeSpecVolAndDerivs on the device over the whole mesh and so
/// covers the EosChoice dispatch, the per-layer loop, MinLayerCell and
/// MaxLayerCell masking, writing the four results to the Eos member arrays,
/// and registering the derivative fields in the Eos group. The math itself is
/// covered point by point over a wider range of states by
/// checkValueGswcSpecVolDerivs below; GSW-C provides expected values here.
void testEosTeos10Derivs() {
   /// Get mesh and coordinate info
   const auto Mesh     = HorzMesh::getDefault();
   const auto VCoord   = VertCoord::getDefault();
   VCoord->NVertLayers = NVertLayers;
   I4 NCellsSize       = Mesh->NCellsSize;
   /// Get Eos instance to test
   Eos *TestEos       = Eos::getInstance();
   TestEos->EosChoice = EosType::Teos10Eos;

   /// Create the ocean state arrays
   Array2DReal SArray = Array2DReal("SArray", NCellsSize, NVertLayers);
   Array2DReal TArray = Array2DReal("TArray", NCellsSize, NVertLayers);
   Array2DReal PArray = Array2DReal("PArray", NCellsSize, NVertLayers);
   deepCopy(TestEos->SpecVol, 0.0);
   deepCopy(TestEos->SpecVolDCt, 0.0);
   deepCopy(TestEos->SpecVolDSa, 0.0);
   deepCopy(TestEos->SpecVolDP, 0.0);

   /// A state that gets saltier, colder and deeper with depth, spanning a
   /// realistic part of the oceanographic range over the column
   parallelFor(
       "populateDerivArrays", {Mesh->NCellsAll, NVertLayers},
       KOKKOS_LAMBDA(I4 ICell, I4 K) {
          SArray(ICell, K) = Sa + 0.1_Real * K;
          TArray(ICell, K) = Ct - 0.15_Real * K;
          PArray(ICell, K) = 1.0e6_Real + 1.5e6_Real * K;
       });

   /// Compute specific volume and its derivatives
   TestEos->computeSpecVolAndDerivs(TArray, SArray, PArray);

   /// Take local handles on the Eos members for the reduction kernels
   Array2DReal SpecVol    = TestEos->SpecVol;
   Array2DReal SpecVolDCt = TestEos->SpecVolDCt;
   Array2DReal SpecVolDSa = TestEos->SpecVolDSa;
   Array2DReal SpecVolDP  = TestEos->SpecVolDP;

   /// Expected values per layer from GSW-C, computed on the host and copied to
   /// the device for the comparison
   HostArray1DReal ExpSpecVolH("ExpSpecVolH", NVertLayers);
   HostArray1DReal ExpDCtH("ExpDCtH", NVertLayers);
   HostArray1DReal ExpDSaH("ExpDSaH", NVertLayers);
   HostArray1DReal ExpDPH("ExpDPH", NVertLayers);

   for (int K = 0; K < NVertLayers; ++K) {
      const double SaVal = Sa + 0.1 * K;
      const double CtVal = Ct - 0.15 * K;
      const double PPa   = 1.0e6 + 1.5e6 * K;

      /// GSW-C takes pressure in dbar
      double GswDSa, GswDCt, GswDP;
      gsw_specvol_first_derivatives(SaVal, CtVal, PPa * Pa2Db, &GswDSa, &GswDCt,
                                    &GswDP);

      ExpSpecVolH(K) = gsw_specvol(SaVal, CtVal, PPa * Pa2Db);
      ExpDCtH(K)     = GswDCt;
      ExpDSaH(K)     = GswDSa;
      ExpDPH(K)      = GswDP;
   }

   auto ExpSpecVol = createDeviceMirrorCopy(ExpSpecVolH);
   auto ExpDCt     = createDeviceMirrorCopy(ExpDCtH);
   auto ExpDSa     = createDeviceMirrorCopy(ExpDSaH);
   auto ExpDP      = createDeviceMirrorCopy(ExpDPH);

   const auto &MinLayerCell = VCoord->MinLayerCell;
   const auto &MaxLayerCell = VCoord->MaxLayerCell;

   /// Check all active cells and layers against the expected values
   int NumMismatches = 0;
   parallelReduceOuter(
       "CheckSpecVolDerivs-Teos", {Mesh->NCellsAll},
       KOKKOS_LAMBDA(int ICell, const TeamMember &Team, int &OuterCount) {
          int NumMismatchesCol;
          const int KMin   = MinLayerCell(ICell);
          const int KMax   = MaxLayerCell(ICell);
          const int KRange = vertRange(KMin, KMax);
          parallelReduceInner(
              Team, KRange,
              INNER_LAMBDA(int KOff, int &InnerCount) {
                 const int K = KMin + KOff;
                 if (!Math::isApprox(SpecVol(ICell, K), ExpSpecVol(K),
                                     DerivRTol) or
                     !Math::isApprox(SpecVolDCt(ICell, K), ExpDCt(K), DerivRTol,
                                     DerivDCtATol) or
                     !Math::isApprox(SpecVolDSa(ICell, K), ExpDSa(K),
                                     DerivRTol) or
                     !Math::isApprox(SpecVolDP(ICell, K), ExpDP(K),
                                     DerivDPRTol)) {
                    InnerCount++;
                 }
              },
              NumMismatchesCol);

          singleInner(Team, [&]() { OuterCount += NumMismatchesCol; });
       },
       NumMismatches);

   // If test fails, print bad values and abort
   if (NumMismatches != 0) {
      auto SpecVolH    = createHostMirrorCopy(SpecVol);
      auto SpecVolDCtH = createHostMirrorCopy(SpecVolDCt);
      auto SpecVolDSaH = createHostMirrorCopy(SpecVolDSa);
      auto SpecVolDPH  = createHostMirrorCopy(SpecVolDP);
      for (int I = 0; I < Mesh->NCellsAll; ++I) {
         for (int K = 0; K < NVertLayers; ++K) {
            if (!Math::isApprox(SpecVolH(I, K), ExpSpecVolH(K), DerivRTol))
               LOG_ERROR("EosTest: SpecVol Deriv Bad Value: "
                         "SpecVol({},{}) = {}; Expected {}",
                         I, K, SpecVolH(I, K), ExpSpecVolH(K));
            if (!Math::isApprox(SpecVolDCtH(I, K), ExpDCtH(K), DerivRTol,
                                DerivDCtATol))
               LOG_ERROR("EosTest: SpecVolDCt Bad Value: "
                         "SpecVolDCt({},{}) = {}; Expected {}",
                         I, K, SpecVolDCtH(I, K), ExpDCtH(K));
            if (!Math::isApprox(SpecVolDSaH(I, K), ExpDSaH(K), DerivRTol))
               LOG_ERROR("EosTest: SpecVolDSa Bad Value: "
                         "SpecVolDSa({},{}) = {}; Expected {}",
                         I, K, SpecVolDSaH(I, K), ExpDSaH(K));
            if (!Math::isApprox(SpecVolDPH(I, K), ExpDPH(K), DerivDPRTol))
               LOG_ERROR("EosTest: SpecVolDP Bad Value: "
                         "SpecVolDP({},{}) = {}; Expected {}",
                         I, K, SpecVolDPH(I, K), ExpDPH(K));
         }
      }
      ABORT_ERROR("EosTest: SpecVol Derivs TEOS FAIL with {} bad values",
                  NumMismatches);
   }

   /// Check that each derivative is registered as a field in the Eos group
   /// with the member array attached, so that it can be written to a stream
   const std::string DerivFldNames[3] = {TestEos->SpecVolDCtFldName,
                                         TestEos->SpecVolDSaFldName,
                                         TestEos->SpecVolDPFldName};
   const Array2DReal DerivArrays[3]   = {SpecVolDCt, SpecVolDSa, SpecVolDP};

   for (int IFld = 0; IFld < 3; ++IFld) {
      const std::string &FldName = DerivFldNames[IFld];

      if (!Field::exists(FldName)) {
         ABORT_ERROR("EosTest: SpecVol Derivs field {} does not exist",
                     FldName);
      }

      if (!FieldGroup::isFieldInGroup(FldName, TestEos->EosGroupName)) {
         ABORT_ERROR("EosTest: SpecVol Derivs field {} not in group {}",
                     FldName, TestEos->EosGroupName);
      }

      auto DerivField = Field::get(FldName);
      auto FieldData  = DerivField->getDataArray<Array2DReal>();
      if (FieldData.data() != DerivArrays[IFld].data()) {
         ABORT_ERROR("EosTest: SpecVol Derivs field {} does not alias the "
                     "Eos member array",
                     FldName);
      }
   }

   return;
}

/// Test the array-level linear EOS specific volume derivatives, which are
/// known in closed form from the configured linear coefficients
void testEosLinearDerivs() {
   /// Get mesh and coordinate info
   const auto Mesh     = HorzMesh::getDefault();
   const auto VCoord   = VertCoord::getDefault();
   VCoord->NVertLayers = NVertLayers;
   I4 NCellsSize       = Mesh->NCellsSize;
   /// Get Eos instance to test
   Eos *TestEos       = Eos::getInstance();
   TestEos->EosChoice = EosType::LinearEos;

   /// Create and fill ocean state arrays
   Array2DReal SArray = Array2DReal("SArray", NCellsSize, NVertLayers);
   Array2DReal TArray = Array2DReal("TArray", NCellsSize, NVertLayers);
   Array2DReal PArray = Array2DReal("PArray", NCellsSize, NVertLayers);
   deepCopy(SArray, Sa);
   deepCopy(TArray, Ct);
   deepCopy(PArray, P);
   deepCopy(TestEos->SpecVol, 0.0);
   deepCopy(TestEos->SpecVolDCt, 0.0);
   deepCopy(TestEos->SpecVolDSa, 0.0);
   deepCopy(TestEos->SpecVolDP, 0.0);

   TestEos->computeSpecVolAndDerivs(TArray, SArray, PArray);

   /// Take local handles on the Eos members for the reduction kernels
   Array2DReal SpecVol    = TestEos->SpecVol;
   Array2DReal SpecVolDCt = TestEos->SpecVolDCt;
   Array2DReal SpecVolDSa = TestEos->SpecVolDSa;
   Array2DReal SpecVolDP  = TestEos->SpecVolDP;

   const auto &MinLayerCell = VCoord->MinLayerCell;
   const auto &MaxLayerCell = VCoord->MaxLayerCell;

   /// Check all array values against the expected values
   int NumMismatches = 0;
   parallelReduceOuter(
       "CheckSpecVolDerivs-linear", {Mesh->NCellsAll},
       KOKKOS_LAMBDA(int ICell, const TeamMember &Team, int &OuterCount) {
          int NumMismatchesCol;
          const int KMin   = MinLayerCell(ICell);
          const int KMax   = MaxLayerCell(ICell);
          const int KRange = vertRange(KMin, KMax);
          parallelReduceInner(
              Team, KRange,
              INNER_LAMBDA(int KOff, int &InnerCount) {
                 const int K = KMin + KOff;
                 if (!Math::isApprox(SpecVol(ICell, K), LinearExpValue, RTol) or
                     !Math::isApprox(SpecVolDCt(ICell, K), LinearDCtExpValue,
                                     RTol) or
                     !Math::isApprox(SpecVolDSa(ICell, K), LinearDSaExpValue,
                                     RTol) or
                     SpecVolDP(ICell, K) != 0.0_Real) {
                    InnerCount++;
                 }
              },
              NumMismatchesCol);

          singleInner(Team, [&]() { OuterCount += NumMismatchesCol; });
       },
       NumMismatches);

   // If test fails, print bad values and abort
   if (NumMismatches != 0) {
      auto SpecVolDCtH = createHostMirrorCopy(SpecVolDCt);
      auto SpecVolDSaH = createHostMirrorCopy(SpecVolDSa);
      auto SpecVolDPH  = createHostMirrorCopy(SpecVolDP);
      for (int I = 0; I < Mesh->NCellsAll; ++I) {
         for (int K = 0; K < NVertLayers; ++K) {
            if (!Math::isApprox(SpecVolDCtH(I, K), LinearDCtExpValue, RTol))
               LOG_ERROR("EosTest: SpecVolDCt Linear Bad Value: "
                         "SpecVolDCt({},{}) = {}; Expected {}",
                         I, K, SpecVolDCtH(I, K), LinearDCtExpValue);
            if (!Math::isApprox(SpecVolDSaH(I, K), LinearDSaExpValue, RTol))
               LOG_ERROR("EosTest: SpecVolDSa Linear Bad Value: "
                         "SpecVolDSa({},{}) = {}; Expected {}",
                         I, K, SpecVolDSaH(I, K), LinearDSaExpValue);
            if (SpecVolDPH(I, K) != 0.0_Real)
               LOG_ERROR("EosTest: SpecVolDP Linear Bad Value: "
                         "SpecVolDP({},{}) = {}; Expected 0",
                         I, K, SpecVolDPH(I, K));
         }
      }
      ABORT_ERROR("EosTest: SpecVol Derivs Linear FAIL with {} bad values",
                  NumMismatches);
   }

   return;
}

/// Test the array-level constant EOS specific volume derivatives, all of which
/// must be identically zero
void testEosConstantDerivs() {
   /// Get mesh and coordinate info
   const auto Mesh     = HorzMesh::getDefault();
   const auto VCoord   = VertCoord::getDefault();
   VCoord->NVertLayers = NVertLayers;
   I4 NCellsSize       = Mesh->NCellsSize;
   /// Get Eos instance to test
   Eos *TestEos       = Eos::getInstance();
   TestEos->EosChoice = EosType::ConstantEos;

   /// Create and fill ocean state arrays
   Array2DReal SArray = Array2DReal("SArray", NCellsSize, NVertLayers);
   Array2DReal TArray = Array2DReal("TArray", NCellsSize, NVertLayers);
   Array2DReal PArray = Array2DReal("PArray", NCellsSize, NVertLayers);
   deepCopy(SArray, Sa);
   deepCopy(TArray, Ct);
   deepCopy(PArray, P);
   deepCopy(TestEos->SpecVol, 0.0);
   deepCopy(TestEos->SpecVolDCt, 0.0);
   deepCopy(TestEos->SpecVolDSa, 0.0);
   deepCopy(TestEos->SpecVolDP, 0.0);

   TestEos->computeSpecVolAndDerivs(TArray, SArray, PArray);

   /// Take local handles on the Eos members for the reduction kernels
   Array2DReal SpecVol    = TestEos->SpecVol;
   Array2DReal SpecVolDCt = TestEos->SpecVolDCt;
   Array2DReal SpecVolDSa = TestEos->SpecVolDSa;
   Array2DReal SpecVolDP  = TestEos->SpecVolDP;

   const auto &MinLayerCell = VCoord->MinLayerCell;
   const auto &MaxLayerCell = VCoord->MaxLayerCell;

   /// Check all array values against the expected values
   int NumMismatches = 0;
   parallelReduceOuter(
       "CheckSpecVolDerivs-Constant", {Mesh->NCellsAll},
       KOKKOS_LAMBDA(int ICell, const TeamMember &Team, int &OuterCount) {
          int NumMismatchesCol;
          const int KMin   = MinLayerCell(ICell);
          const int KMax   = MaxLayerCell(ICell);
          const int KRange = vertRange(KMin, KMax);
          parallelReduceInner(
              Team, KRange,
              INNER_LAMBDA(int KOff, int &InnerCount) {
                 const int K = KMin + KOff;
                 if (!Math::isApprox(SpecVol(ICell, K), ConstantExpValue,
                                     RTol) or
                     SpecVolDCt(ICell, K) != 0.0_Real or
                     SpecVolDSa(ICell, K) != 0.0_Real or
                     SpecVolDP(ICell, K) != 0.0_Real) {
                    InnerCount++;
                 }
              },
              NumMismatchesCol);

          singleInner(Team, [&]() { OuterCount += NumMismatchesCol; });
       },
       NumMismatches);

   if (NumMismatches != 0) {
      ABORT_ERROR("EosTest: SpecVol Derivs Constant FAIL with {} bad values",
                  NumMismatches);
   }

   return;
}

/// Test all Eos::calcCtFreezing pathways (Teos10, Linear, Constant)
void testCalcCtFreezing() {
   const Real RTol = 1e-10;

   constexpr Real SaturationFrac = 0.0;
   constexpr Real PPa            = 5.0e6; // pressure in Pa (500 dbar)
   constexpr Real SaLocal        = 32.0;

   /// GSW-C takes pressure in dbar
   const Real CtTeosExpected =
       gsw_ct_freezing_poly(SaLocal, PPa * Pa2Db, SaturationFrac);
   const Real CtTeos =
       Eos::calcCtFreezing(EosType::Teos10Eos, SaLocal, PPa, SaturationFrac);
   if (!Math::isApprox(CtTeos, CtTeosExpected, RTol)) {
      ABORT_ERROR("testCalcCtFreezing: Teos10 FAIL, expected {}, got {}",
                  CtTeosExpected, CtTeos);
   }

   const Real CtLinearExpected = -0.054_Real * SaLocal / Psu2Gpkg;
   const Real CtLinear =
       Eos::calcCtFreezing(EosType::LinearEos, SaLocal, PPa, SaturationFrac);
   if (!Math::isApprox(CtLinear, CtLinearExpected, RTol)) {
      ABORT_ERROR("testCalcCtFreezing: Linear FAIL, expected {}, got {}",
                  CtLinearExpected, CtLinear);
   }

   const Real CtConstExpected = -1.9_Real;
   const Real CtConst =
       Eos::calcCtFreezing(EosType::ConstantEos, SaLocal, PPa, SaturationFrac);
   if (!Math::isApprox(CtConst, CtConstExpected, RTol)) {
      ABORT_ERROR("testCalcCtFreezing: Constant FAIL, expected {}, got {}",
                  CtConstExpected, CtConst);
   }

   return;
}

/// Check negative salinity handling in TEOS-10 EOS functions.
void testNegativeSalinityTeos10() {
   Eos *TestEos       = Eos::getInstance();
   TestEos->EosChoice = EosType::Teos10Eos;
   Teos10Eos Teos(VertCoord::getDefault());

   constexpr Real PPa        = 5.0e6; // pressure in Pa (500 dbar)
   constexpr Real Pt         = 10.0;
   const Real PtFromCtAtZero = TestEos->calcPtFromCt(0.0_Real, Ct);
   const Real CtFromPtAtZero = TestEos->calcCtFromPt(0.0_Real, Pt);
   const Real CtFreezingAtZero =
       Eos::calcCtFreezing(EosType::Teos10Eos, 0.0_Real, PPa, 0.0_Real);
   const Real CtFreezingLinearAtZero =
       Eos::calcCtFreezing(EosType::LinearEos, 0.0_Real, PPa, 0.0_Real);
   const Real NegativeSalinity[2] = {-1.0_Real, -2.0_Real};

   for (const Real SaValue : NegativeSalinity) {
      const Real PtFromCt = TestEos->calcPtFromCt(SaValue, Ct);
      const Real CtFromPt = TestEos->calcCtFromPt(SaValue, Pt);
      const Real CtFreezing =
          Eos::calcCtFreezing(EosType::Teos10Eos, SaValue, PPa, 0.0_Real);
      const Real CtFreezingLinear =
          Eos::calcCtFreezing(EosType::LinearEos, SaValue, PPa, 0.0_Real);
      if (!Math::isApprox(PtFromCt, PtFromCtAtZero, RTol) ||
          !Math::isApprox(CtFromPt, CtFromPtAtZero, RTol) ||
          !Math::isApprox(CtFreezing, CtFreezingAtZero, RTol) ||
          !Math::isApprox(CtFreezingLinear, CtFreezingLinearAtZero, RTol)) {
         ABORT_ERROR("testNegativeSalinityTeos10: clamped conversion mismatch "
                     "at Sa={}",
                     SaValue);
      }

      Real SpecVol, SpecVolDCt, SpecVolDSa, SpecVolDP;
      Teos.calcSpecVolAndDerivsAtPoint(Ct, SaValue, PPa, SpecVol, SpecVolDCt,
                                       SpecVolDSa, SpecVolDP);
      const Real Alpha = Eos::computeAlpha(EosType::Teos10Eos, SaValue, Ct, PPa,
                                           SpecVol, 0.0_Real);
      const Real Beta  = Eos::computeBeta(EosType::Teos10Eos, SaValue, Ct, PPa,
                                          SpecVol, 0.0_Real);
      if (Math::isnan(SpecVol) || Math::isinf(SpecVol) ||
          Math::isnan(SpecVolDCt) || Math::isinf(SpecVolDCt) ||
          Math::isnan(SpecVolDSa) || Math::isinf(SpecVolDSa) ||
          Math::isnan(SpecVolDP) || Math::isinf(SpecVolDP) ||
          Math::isnan(Alpha) || Math::isinf(Alpha) || Math::isnan(Beta) ||
          Math::isinf(Beta)) {
         ABORT_ERROR("testNegativeSalinityTeos10: non-finite EOS output at "
                     "Sa={}",
                     SaValue);
      }
   }
   LOG_INFO("testNegativeSalinityTeos10: PASS");
}

/// Check the Absolute to Practical Salinity conversion against GSW-C, first
/// at chosen points (including the Baltic Sea, where TEOS-10 uses a separate
/// relation, and a point south of the SAAR atlas, where the latitude is
/// clamped), then on the device for every owned cell of the test mesh
void testSalinityConversion() {
   const Real SalRTol = 1e-12;

   constexpr int NSaConv          = 4;
   const Real SaConvTest[NSaConv] = {5.0, 20.0, 35.0, 40.0}; // g/kg
   constexpr int NPoints          = 8;
   // The last point lies just past the North Pole, as a pole cell's latitude
   // can in single precision
   const Real LonDegTest[NPoints]   = {19.0,  36.0, -150.0, 210.0,
                                       -30.0, 0.0,  180.0,  0.0};
   const Real LatDegTest[NPoints]   = {58.0,  41.5, 30.0,  30.0,
                                       -60.0, 0.0,  -87.0, 90.0000036};
   const bool InBalticTest[NPoints] = {true,  false, false, false,
                                       false, false, false, false};

   for (int IPt = 0; IPt < NPoints; ++IPt) {
      const Real LonDeg = LonDegTest[IPt];
      const Real LatDeg = LatDegTest[IPt];
      const Real GswLat = std::clamp(LatDeg, SalinityConversion::MinLatDeg,
                                     SalinityConversion::MaxLatDeg);

      if (InBalticTest[IPt] !=
          (gsw_sp_from_sa_baltic(35.0, LonDeg, GswLat) < GSW_ERROR_LIMIT)) {
         ABORT_ERROR("testSalinityConversion: point ({}, {}) is not where the "
                     "test expects relative to the Baltic Sea",
                     LonDeg, LatDeg);
      }

      Real Slope, Offset;
      SalinityConversion::calcCoeffs(LonDeg * Deg2Rad, LatDeg * Deg2Rad, Slope,
                                     Offset);

      for (int ISa = 0; ISa < NSaConv; ++ISa) {
         const Real SaVal      = SaConvTest[ISa];
         const Real SpExpected = gsw_sp_from_sa(SaVal, 0.0, LonDeg, GswLat);
         const Real SpVal      = Slope * SaVal + Offset;
         if (!Math::isApprox(SpVal, SpExpected, SalRTol)) {
            ABORT_ERROR("testSalinityConversion: Sp FAIL at ({}, {}) and "
                        "Sa={}, expected {}, got {}",
                        LonDeg, LatDeg, SaVal, SpExpected, SpVal);
         }
         const Real SaExpected = gsw_sa_from_sp(SpVal, 0.0, LonDeg, GswLat);
         const Real SaBack     = (SpVal - Offset) / Slope;
         if (!Math::isApprox(SaBack, SaExpected, SalRTol)) {
            ABORT_ERROR("testSalinityConversion: Sa FAIL at ({}, {}) and "
                        "Sp={}, expected {}, got {}",
                        LonDeg, LatDeg, SpVal, SaExpected, SaBack);
         }
      }
   }

   // Device conversion over the mesh, against GSW-C on the host
   const auto *Mesh = HorzMesh::getDefault();
   const I4 NCells  = Mesh->NCellsOwned;
   const Real SaVal = 35.0;
   Eos *TestEos     = Eos::getInstance();
   OMEGA_SCOPE(SalCnv, TestEos->SalinityConv);

   Array1DReal SpArray("SpArray", NCells);
   Array1DReal SaArray("SaArray", NCells);
   parallelFor(
       {NCells}, KOKKOS_LAMBDA(I4 ICell) {
          SpArray(ICell) = SalCnv.calcSpFromSa(ICell, SaVal);
          SaArray(ICell) = SalCnv.calcSaFromSp(ICell, SpArray(ICell));
       });
   auto SpArrayH = createHostMirrorCopy(SpArray);
   auto SaArrayH = createHostMirrorCopy(SaArray);

   I4 NumBad = 0;
   for (I4 ICell = 0; ICell < NCells; ++ICell) {
      Real SpExpected = SaVal / Psu2Gpkg;
      if (Mesh->OnSphere) {
         const Real LonDeg = Mesh->LonCellH(ICell) * Rad2Deg;
         const Real LatDeg = std::clamp(Mesh->LatCellH(ICell) * Rad2Deg,
                                        SalinityConversion::MinLatDeg,
                                        SalinityConversion::MaxLatDeg);
         SpExpected        = gsw_sp_from_sa(SaVal, 0.0, LonDeg, LatDeg);
      }
      if (!Math::isApprox(SpArrayH(ICell), SpExpected, SalRTol) ||
          !Math::isApprox(SaArrayH(ICell), SaVal, SalRTol)) {
         ++NumBad;
      }
   }
   if (NumBad > 0) {
      ABORT_ERROR("testSalinityConversion: mesh FAIL with {} bad cells",
                  NumBad);
   }

   LOG_INFO("testSalinityConversion: PASS");
}

/// Finalize and clean up all test infrastructure
void finalizeEosTest() {
   Eos::destroyInstance();
   VertCoord::clear();
   HorzMesh::clear();
   Halo::clear();
   Decomp::clear();
   Field::clear();
   Dimension::clear();
   MachEnv::removeAll();
}

/// Test that the external GSW-C library returns the expected specific volume
void checkValueGswcSpecVol() {
   const Real RTol = 1e-10;

   /// Get specific volume from GSW-C library
   double SpecVol = gsw_specvol(Sa, Ct, P * Pa2Db);
   /// Check the value against the expected TEOS-10 value
   bool Check = Math::isApprox(SpecVol, TeosSVExpValue, RTol);
   if (!Check) {
      ABORT_ERROR("checkValueGswcSpecVol: SpecVol FAIL, expected {}, got {}",
                  TeosSVExpValue, SpecVol);
   }
   return;
}

/// Test that the external GSW-C library returns the expected N2
void checkValueGswcN2() {
   const Real RTol = 1e-10;

   // Number of intervals (nz)
   int Nz = 2;

   // Input arrays: length nz+1
   double Salt[4] = {Sa - 1.0, Sa, Sa + 1.0}; // Absolute Salinity (g/kg)
   double Temp[4] = {Ct + 15.0, Ct + 10.0,
                     Ct + 5.0}; // Conservative Temperature (deg C)
   // Pressure (dbar, as GSW-C expects), matching PArray in
   // testBruntVaisalaFreqSqTeos10
   double Press[4] = {P * Pa2Db, (P + 1.0e4) * Pa2Db, (P + 2.0e4) * Pa2Db};

   // Latitude (degrees north)
   double Latitude[4] = {0.0, 0.0, 0.0};

   // Output arrays: length nz
   double N2[Nz];   // Brunt–Väisälä frequency squared
   double PMid[Nz]; // Midpoint pressure

   /// Get specific volume from GSW-C library
   gsw_nsquared(Salt, Temp, Press, Latitude, Nz, N2, PMid);

   /// Check the value against the expected TEOS-10 value
   bool Check = Math::isApprox(N2[0], GswBVFExpValue, RTol);
   if (!Check) {
      ABORT_ERROR("checkValueGswcN2: N2 FAIL, expected {}, got {}",
                  GswBVFExpValue, N2[0]);
   }
   return;
}

/// Test that the calcCtFreezing function returns the expected value
void checkValueGswcCtFreezing() {
   const Real RTol = 1e-10;

   constexpr Real SaturationFrac = 0.0;
   constexpr Real P              = 5.0e6; // Pressure in Pa (500 dbar)
   constexpr Real Sa             = 32.0;

   /// Get freezing temperature from GSW-C library
   double CtFreezGswc = gsw_ct_freezing_poly(Sa, P * Pa2Db, SaturationFrac);
   double CtFreez     = Teos10Eos::calcCtFreezingTeos10(Sa, P, SaturationFrac);

   /// Check the value against the GSW-C value
   bool Check = Math::isApprox(CtFreezGswc, CtFreez, RTol);
   if (!Check) {
      ABORT_ERROR("checkValueGswcCtFreezing: CtFreez FAIL, expected {}, got {}",
                  CtFreezGswc, CtFreez);
   }
   return;
}

/// Relative difference between two values, zero when both vanish
Real relDiff(Real X, Real Y) {
   const Real Scale = Math::max(Math::abs(X), Math::abs(Y));
   return Scale > 0.0 ? Math::abs(X - Y) / Scale : 0.0;
}

/// Test the TEOS-10 specific volume derivatives against the GSW-C library over
/// a range of states.
///
/// GSW-C is used here unmodified and through its public API, as an independent
/// oracle. The Omega implementation does not derive from it: the derivatives
/// are the analytic derivatives of the Roquet et al. 2015 polynomial that the
/// Teos10Eos functor already carries.
///
/// This is the test of the polynomial itself, as opposed to
/// testEosTeos10Derivs above, which tests the array-level machinery. It calls
/// the point-wise calcSpecVolAndDerivsAtPoint on the host at every combination
/// of the salinity, temperature and pressure values in SaTest, CtTest and
/// PTest, which reach the corners of the oceanographic range -- fresh and
/// salty, freezing and warm, surface and 10000 dbar -- rather than the single
/// realistic profile the mesh test uses. A dropped or mis-scaled term shows up
/// here, and the tolerances are tight enough to say so.
void checkValueGswcSpecVolDerivs() {

   Teos10Eos TestEos(VertCoord::getDefault());

   int NumBad     = 0;
   Real WorstSv   = 0.0;
   Real WorstDCt  = 0.0;
   Real WorstDSa  = 0.0;
   Real WorstDP   = 0.0;
   int NumChecked = 0;

   for (int ISa = 0; ISa < NSaTest; ++ISa) {
      for (int ICt = 0; ICt < NCtTest; ++ICt) {
         for (int IP = 0; IP < NPTest; ++IP) {

            const Real SaVal = SaTest[ISa];
            const Real CtVal = CtTest[ICt];
            const Real PPa   = PTest[IP];

            Real SpecVol, SpecVolDCt, SpecVolDSa, SpecVolDP;
            TestEos.calcSpecVolAndDerivsAtPoint(
                CtVal, SaVal, PPa, SpecVol, SpecVolDCt, SpecVolDSa, SpecVolDP);

            /// GSW-C takes pressure in dbar and returns the derivatives per
            /// (g/kg), per degC, and per Pa
            const double PDb = PPa * Pa2Db;
            double GswDSa, GswDCt, GswDP;
            gsw_specvol_first_derivatives(SaVal, CtVal, PDb, &GswDSa, &GswDCt,
                                          &GswDP);
            const double GswSpecVol = gsw_specvol(SaVal, CtVal, PDb);

            WorstSv  = Math::max(WorstSv, relDiff(SpecVol, GswSpecVol));
            WorstDCt = Math::max(WorstDCt, relDiff(SpecVolDCt, GswDCt));
            WorstDSa = Math::max(WorstDSa, relDiff(SpecVolDSa, GswDSa));
            WorstDP  = Math::max(WorstDP, relDiff(SpecVolDP, GswDP));
            ++NumChecked;

            if (!Math::isApprox(SpecVol, GswSpecVol, DerivRTol)) {
               LOG_ERROR("EosTest: SpecVol Bad Value at Sa={}, Ct={}, "
                         "P={} Pa: expected {}, got {}",
                         SaVal, CtVal, PPa, GswSpecVol, SpecVol);
               ++NumBad;
            }
            if (!Math::isApprox(SpecVolDCt, GswDCt, DerivRTol, DerivDCtATol)) {
               LOG_ERROR("EosTest: SpecVolDCt Bad Value at Sa={}, Ct={}, "
                         "P={} Pa: expected {}, got {}",
                         SaVal, CtVal, PPa, GswDCt, SpecVolDCt);
               ++NumBad;
            }
            if (!Math::isApprox(SpecVolDSa, GswDSa, DerivRTol)) {
               LOG_ERROR("EosTest: SpecVolDSa Bad Value at Sa={}, Ct={}, "
                         "P={} Pa: expected {}, got {}",
                         SaVal, CtVal, PPa, GswDSa, SpecVolDSa);
               ++NumBad;
            }
            if (!Math::isApprox(SpecVolDP, GswDP, DerivDPRTol)) {
               LOG_ERROR("EosTest: SpecVolDP Bad Value at Sa={}, Ct={}, "
                         "P={} Pa: expected {}, got {}",
                         SaVal, CtVal, PPa, GswDP, SpecVolDP);
               ++NumBad;
            }
         }
      }
   }

   LOG_INFO("EosTest: TEOS-10 derivatives vs GSW-C over {} states, max "
            "relative difference: SpecVol {}, d/dCt {}, d/dSa {}, d/dP {}",
            NumChecked, WorstSv, WorstDCt, WorstDSa, WorstDP);

   if (NumBad != 0) {
      ABORT_ERROR("EosTest: SpecVol derivatives vs GSW-C FAIL with {} bad "
                  "values",
                  NumBad);
   }

   return;
}

/// Check the specific volume derivatives against centered finite differences of
/// the Omega specific volume itself.
///
/// This overlaps the GSW-C comparison above whenever that library is present
/// and correct, and that is deliberate: it pins the unit convention of the
/// Omega interface -- per degC, per (g/kg), and per Pa -- without reference to
/// GSW. A change that silently made the pressure derivative per dbar instead,
/// a factor of 1e4, would be caught here as well as there.
void checkFiniteDiffSpecVolDerivs() {

   Teos10Eos TestEos(VertCoord::getDefault());

   /// Step sizes and tolerance are set by the finite difference itself: large
   /// enough that the difference of two specific volumes is not lost to
   /// roundoff, small enough that the truncation error stays below the
   /// tolerance.
   const Real DCtStep  = 1.0e-2;  // degC
   const Real DSaStep  = 1.0e-2;  // g/kg
   const Real DPStep   = 1.0e5;   // Pa (10 dbar)
   const Real FDRTol   = 1.0e-5;  // limited by finite difference truncation
   const Real FDCtATol = 1.0e-14; // finite difference noise floor
   const Real FDSaATol = 1.0e-14;
   const Real FDPATol  = 1.0e-20;

   /// Evaluate only the specific volume at a perturbed state
   auto SpecVolAt = [&TestEos](Real CtVal, Real SaVal, Real PPa) {
      Real SpecVol, DCt, DSa, DP;
      TestEos.calcSpecVolAndDerivsAtPoint(CtVal, SaVal, PPa, SpecVol, DCt, DSa,
                                          DP);
      return SpecVol;
   };

   int NumBad = 0;

   for (int ISa = 0; ISa < NSaTest; ++ISa) {
      for (int ICt = 0; ICt < NCtTest; ++ICt) {
         for (int IP = 0; IP < NPTest; ++IP) {

            const Real SaVal = SaTest[ISa];
            const Real CtVal = CtTest[ICt];
            const Real PPa   = PTest[IP];

            Real SpecVol, SpecVolDCt, SpecVolDSa, SpecVolDP;
            TestEos.calcSpecVolAndDerivsAtPoint(
                CtVal, SaVal, PPa, SpecVol, SpecVolDCt, SpecVolDSa, SpecVolDP);

            const Real FDCt = (SpecVolAt(CtVal + DCtStep, SaVal, PPa) -
                               SpecVolAt(CtVal - DCtStep, SaVal, PPa)) /
                              (2.0_Real * DCtStep);
            const Real FDSa = (SpecVolAt(CtVal, SaVal + DSaStep, PPa) -
                               SpecVolAt(CtVal, SaVal - DSaStep, PPa)) /
                              (2.0_Real * DSaStep);
            const Real FDP  = (SpecVolAt(CtVal, SaVal, PPa + DPStep) -
                               SpecVolAt(CtVal, SaVal, PPa - DPStep)) /
                              (2.0_Real * DPStep);

            if (!Math::isApprox(SpecVolDCt, FDCt, FDRTol, FDCtATol)) {
               LOG_ERROR("EosTest: SpecVolDCt disagrees with finite difference "
                         "at Sa={}, Ct={}, P={} Pa: {} vs {}",
                         SaVal, CtVal, PTest[IP], SpecVolDCt, FDCt);
               ++NumBad;
            }
            if (!Math::isApprox(SpecVolDSa, FDSa, FDRTol, FDSaATol)) {
               LOG_ERROR("EosTest: SpecVolDSa disagrees with finite difference "
                         "at Sa={}, Ct={}, P={} Pa: {} vs {}",
                         SaVal, CtVal, PTest[IP], SpecVolDSa, FDSa);
               ++NumBad;
            }
            if (!Math::isApprox(SpecVolDP, FDP, FDRTol, FDPATol)) {
               LOG_ERROR("EosTest: SpecVolDP disagrees with finite difference "
                         "at Sa={}, Ct={}, P={} Pa: {} vs {}",
                         SaVal, CtVal, PTest[IP], SpecVolDP, FDP);
               ++NumBad;
            }
         }
      }
   }

   if (NumBad != 0) {
      ABORT_ERROR("EosTest: SpecVol derivatives vs finite differences FAIL "
                  "with {} bad values",
                  NumBad);
   }

   return;
}

/// Test the thermal expansion and haline contraction coefficients used by the
/// TEOS-10 Brunt-Vaisala frequency against the GSW-C library.
///
/// These are the specific volume derivatives divided by the specific volume,
/// so this covers the same polynomial from the other side. Before this check
/// existed, calcAlpha and calcBeta were exercised only through the single
/// hardcoded BruntVaisalaFreqSq value below, which is too loose to catch a
/// mistake in either of them.
void checkValueGswcAlphaBeta() {

   Teos10Eos TestEos(VertCoord::getDefault());
   Teos10BruntVaisalaFreqSq TestBvf(VertCoord::getDefault());

   int NumBad      = 0;
   Real WorstAlpha = 0.0;
   Real WorstBeta  = 0.0;

   for (int ISa = 0; ISa < NSaTest; ++ISa) {
      for (int ICt = 0; ICt < NCtTest; ++ICt) {
         for (int IP = 0; IP < NPTest; ++IP) {

            const Real SaVal = SaTest[ISa];
            const Real CtVal = CtTest[ICt];
            const Real PPa   = PTest[IP];

            Real SpecVol, SpecVolDCt, SpecVolDSa, SpecVolDP;
            TestEos.calcSpecVolAndDerivsAtPoint(
                CtVal, SaVal, PPa, SpecVol, SpecVolDCt, SpecVolDSa, SpecVolDP);

            const Real Alpha = TestBvf.calcAlpha(SaVal, CtVal, PPa, SpecVol);
            const Real Beta  = TestBvf.calcBeta(SaVal, CtVal, PPa, SpecVol);

            /// GSW-C takes pressure in dbar
            double GswSpecVol, GswAlpha, GswBeta;
            gsw_specvol_alpha_beta(SaVal, CtVal, PPa * Pa2Db, &GswSpecVol,
                                   &GswAlpha, &GswBeta);

            WorstAlpha = Math::max(WorstAlpha, relDiff(Alpha, GswAlpha));
            WorstBeta  = Math::max(WorstBeta, relDiff(Beta, GswBeta));

            if (!Math::isApprox(Alpha, GswAlpha, DerivRTol, AlphaATol)) {
               LOG_ERROR("EosTest: Alpha Bad Value at Sa={}, Ct={}, "
                         "P={} Pa: expected {}, got {}",
                         SaVal, CtVal, PPa, GswAlpha, Alpha);
               ++NumBad;
            }
            if (!Math::isApprox(Beta, GswBeta, DerivRTol)) {
               LOG_ERROR("EosTest: Beta Bad Value at Sa={}, Ct={}, "
                         "P={} Pa: expected {}, got {}",
                         SaVal, CtVal, PPa, GswBeta, Beta);
               ++NumBad;
            }
         }
      }
   }

   LOG_INFO("EosTest: alpha and beta vs GSW-C, max relative difference: "
            "alpha {}, beta {}",
            WorstAlpha, WorstBeta);

   if (NumBad != 0) {
      ABORT_ERROR("EosTest: alpha and beta vs GSW-C FAIL with {} bad values",
                  NumBad);
   }

   return;
}

/// Test that the Eos CT-from-PT helper matches GSW-C
void checkValueGswcCtFromPt() {
   Eos *TestEos       = Eos::getInstance();
   TestEos->EosChoice = EosType::Teos10Eos;

   Real CtExpValue = gsw_ct_from_pt(Sa, Ct);
   Real CtTeos     = TestEos->calcCtFromPt(Sa, Ct);
   bool Check      = Math::isApprox(CtTeos, CtExpValue, RTol);
   if (!Check) {
      ABORT_ERROR("checkValueGswcCtFromPt: Ct FAIL, expected {}, got {}",
                  CtExpValue, CtTeos);
   }
   return;
}

/// Test that the Eos PT-from-CT helper matches GSW-C
void checkValueGswcPtFromCt() {
   Eos *TestEos       = Eos::getInstance();
   TestEos->EosChoice = EosType::Teos10Eos;

   Real PtExpValue = gsw_pt_from_ct(Sa, Ct);
   Real PtTeos     = TestEos->calcPtFromCt(Sa, Ct);
   bool Check      = Math::isApprox(PtTeos, PtExpValue, RTol);
   if (!Check) {
      ABORT_ERROR("checkValueGswcPtFromCt: Pt FAIL, expected {}, got {}",
                  PtExpValue, PtTeos);
   }
   return;
}

// The GSW port uses double even when Omega Real is single precision.
bool isApproxGswDouble(double X, double Y, double ATol) {
   constexpr double GswRTol = 1e-11;
   return std::isfinite(X) && std::isfinite(Y) &&
          std::abs(X - Y) <=
              std::max(ATol, GswRTol * std::max(std::abs(X), std::abs(Y)));
}

// Match GSW outputs, treating NaN and the GSW invalid sentinel as exact.
bool matchesGswOutput(double Actual, double Expected, double ATol) {
   if (std::isnan(Expected))
      return std::isnan(Actual);
   if (Expected > GSW_ERROR_LIMIT)
      return Actual == Expected;
   return isApproxGswDouble(Actual, Expected, ATol);
}

/// Compare double-precision temperature conversions on the device with GSW.
void checkValueGswcTemperatureConversions() {
   const double Salinities[]   = {0.0, 0.1, 35.0, 120.0};
   const double Temperatures[] = {-5.0, -2.0, 0.0, 10.0, 40.0};
   const double Pressures[]    = {0.0, 1.0e7, 5.0e7, 1.0e8};
   constexpr int N             = 4 * 5 * 4;
   Kokkos::View<double *> Sa("TemperatureSalinity", N);
   Kokkos::View<double *> T("TemperatureInput", N);
   Kokkos::View<double *> P("TemperaturePressure", N);
   Kokkos::View<double *> Pt("PotentialTemperature", N);
   Kokkos::View<double *> Ct("ConservativeTemperature", N);
   Kokkos::View<double *> Pt0("PotentialTemperatureFromT", N);
   Kokkos::View<double *> InSitu("InSituTemperatureFromCt", N);
   Kokkos::View<double *> CtFromT("ConservativeTemperatureFromT", N);
   Kokkos::View<double *> H("ExactEnthalpy", N);
   Kokkos::View<double *> Freeze("ExactConservativeFreezing", N);
   Kokkos::View<double *> HSa("EnthalpySalinityDerivative", N);
   Kokkos::View<double *> HCt("EnthalpyTemperatureDerivative", N);
   Kokkos::View<double *> FreezeSa("FreezingSalinityDerivative", N);
   auto SaHost = Kokkos::create_mirror_view(Sa);
   auto THost  = Kokkos::create_mirror_view(T);
   auto PHost  = Kokkos::create_mirror_view(P);
   int I       = 0;
   for (double S : Salinities)
      for (double Temperature : Temperatures)
         for (double Pressure : Pressures) {
            SaHost(I) = S;
            THost(I)  = Temperature;
            PHost(I)  = Pressure;
            ++I;
         }
   Kokkos::deep_copy(Sa, SaHost);
   Kokkos::deep_copy(T, THost);
   Kokkos::deep_copy(P, PHost);
   Kokkos::parallel_for(
       "TemperatureConversions", N, KOKKOS_LAMBDA(int J) {
          Pt(J)      = Teos10Eos::calcPtFromCt(Sa(J), T(J));
          Ct(J)      = Teos10Eos::calcCtFromPt(Sa(J), T(J));
          Pt0(J)     = Teos10Eos::calcPt0FromTExact(Sa(J), T(J), P(J));
          InSitu(J)  = Teos10Eos::calcTFromCtExact(Sa(J), T(J), P(J));
          CtFromT(J) = Teos10Eos::calcCtFromTExact(Sa(J), T(J), P(J));
          H(J)       = Teos10Eos::calcEnthalpyCtExact(Sa(J), T(J), P(J));
          Freeze(J)  = Teos10Eos::calcCtFreezingExact(Sa(J), P(J), 0.0);
          double HS, HT;
          Teos10Eos::calcEnthalpyCtDerivativesExact(Sa(J), T(J), P(J), HS, HT);
          HSa(J)      = HS;
          HCt(J)      = HT;
          FreezeSa(J) = Teos10Eos::calcCtFreezingSaExact(Sa(J), P(J), 0.0);
       });
   auto PtHost  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), Pt);
   auto CtHost  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), Ct);
   auto Pt0Host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), Pt0);
   auto InSituHost =
       Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), InSitu);
   auto CtFromTHost =
       Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), CtFromT);
   auto HHost = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), H);
   auto FreezeHost =
       Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), Freeze);
   auto HSaHost = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), HSa);
   auto HCtHost = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), HCt);
   auto FreezeSaHost =
       Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), FreezeSa);
   for (I = 0; I < N; ++I) {
      const double ExpectedPt      = gsw_pt_from_ct(SaHost(I), THost(I));
      const double ExpectedCt      = gsw_ct_from_pt(SaHost(I), THost(I));
      const double Pdbar           = PHost(I) * 1.0e-4;
      const double ExpectedPt0     = gsw_pt0_from_t(SaHost(I), THost(I), Pdbar);
      const double ExpectedInSitu  = gsw_t_from_ct(SaHost(I), THost(I), Pdbar);
      const double ExpectedCtFromT = gsw_ct_from_t(SaHost(I), THost(I), Pdbar);
      const double ExpectedH =
          gsw_enthalpy_ct_exact(SaHost(I), THost(I), Pdbar);
      const double ExpectedFreeze = gsw_ct_freezing(SaHost(I), Pdbar, 0.0);
      double ExpectedHSa, ExpectedHCt, ExpectedFreezeSa;
      gsw_enthalpy_first_derivatives_ct_exact(SaHost(I), THost(I), Pdbar,
                                              &ExpectedHSa, &ExpectedHCt);
      gsw_ct_freezing_first_derivatives(SaHost(I), Pdbar, 0.0,
                                        &ExpectedFreezeSa, nullptr);
      if (!isApproxGswDouble(PtHost(I), ExpectedPt, 1e-10) ||
          !isApproxGswDouble(CtHost(I), ExpectedCt, 1e-10) ||
          !isApproxGswDouble(Pt0Host(I), ExpectedPt0, 1e-10) ||
          !isApproxGswDouble(InSituHost(I), ExpectedInSitu, 1e-10) ||
          !isApproxGswDouble(CtFromTHost(I), ExpectedCtFromT, 1e-10) ||
          !isApproxGswDouble(HHost(I), ExpectedH, 1e-7) ||
          !isApproxGswDouble(FreezeHost(I), ExpectedFreeze, 1e-10) ||
          !isApproxGswDouble(HSaHost(I), ExpectedHSa, 1e-10) ||
          !isApproxGswDouble(HCtHost(I), ExpectedHCt, 1e-9) ||
          !isApproxGswDouble(FreezeSaHost(I), ExpectedFreezeSa, 1e-12)) {
         ABORT_ERROR("Temperature conversions differ from GSW at index {}: "
                     "Pt={} expected {}, Ct={} expected {}, "
                     "Pt0={} expected {}, T={} expected {}, CtFromT={} "
                     "expected {}, H={} expected {}, freezing={} expected {}, "
                     "HSa={} expected {}, HCt={} expected {}, "
                     "freezing Sa={} expected {}",
                     I, PtHost(I), ExpectedPt, CtHost(I), ExpectedCt,
                     Pt0Host(I), ExpectedPt0, InSituHost(I), ExpectedInSitu,
                     CtFromTHost(I), ExpectedCtFromT, HHost(I), ExpectedH,
                     FreezeHost(I), ExpectedFreeze, HSaHost(I), ExpectedHSa,
                     HCtHost(I), ExpectedHCt, FreezeSaHost(I),
                     ExpectedFreezeSa);
      }
   }
}

/// Compare device ice enthalpy conversions against the host GSW functions.
void checkValueGswcIceEnthalpy() {
   constexpr int N              = 5;
   const double Enthalpies[N]   = {-570000.0, -400000.0, -340000.0, -333360.0,
                                   -330000.0};
   const double Temperatures[N] = {-100.0, -30.0, -2.0, 0.0, 2.0};
   Kokkos::View<double *> H("IceEnthalpyInput", N);
   Kokkos::View<double *> Pt("IceTemperatureInput", N);
   Kokkos::View<double *> PtResult("IceTemperatureResult", N);
   Kokkos::View<double *> HResult("IceEnthalpyResult", N);
   auto HHost  = Kokkos::create_mirror_view(H);
   auto PtHost = Kokkos::create_mirror_view(Pt);
   for (int I = 0; I < N; ++I) {
      HHost(I)  = Enthalpies[I];
      PtHost(I) = Temperatures[I];
   }
   Kokkos::deep_copy(H, HHost);
   Kokkos::deep_copy(Pt, PtHost);
   Kokkos::parallel_for(
       "IceEnthalpyConversions", N, KOKKOS_LAMBDA(int I) {
          PtResult(I) = Teos10Eos::calcPtFromPotEnthalpyIcePoly(H(I));
          HResult(I)  = Teos10Eos::calcPotEnthalpyFromPtIcePoly(Pt(I));
       });
   auto PtResultHost =
       Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), PtResult);
   auto HResultHost =
       Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), HResult);
   for (int I = 0; I < N; ++I) {
      const double PtExpected =
          gsw_pt_from_pot_enthalpy_ice_poly(Enthalpies[I]);
      const double HExpected =
          gsw_pot_enthalpy_from_pt_ice_poly(Temperatures[I]);
      if (!isApproxGswDouble(PtResultHost(I), PtExpected, 1e-10) ||
          !isApproxGswDouble(HResultHost(I), HExpected, 1e-7)) {
         ABORT_ERROR("Ice enthalpy conversions differ from GSW at index {}: "
                     "Pt={} expected {}, H={} expected {}",
                     I, PtResultHost(I), PtExpected, HResultHost(I), HExpected);
      }
   }
}

/// Compare in-situ ice temperatures against the host GSW function.
void checkValueGswcTFromPt0Ice() {
   constexpr int N              = 6;
   const double Temperatures[N] = {-273.14, -273.01, -100.0, -30.0, -2.0, 0.0};
   const double Pressures[N]    = {0.0, 1.0e8, 1.0e7, 1.0e8, 1.0e7, 0.0};
   Kokkos::View<double *> Pt("IcePotentialTemperature", N);
   Kokkos::View<double *> P("IcePressure", N);
   Kokkos::View<double *> Result("IceTemperature", N);
   auto PtHost = Kokkos::create_mirror_view(Pt);
   auto PHost  = Kokkos::create_mirror_view(P);
   for (int I = 0; I < N; ++I) {
      PtHost(I) = Temperatures[I];
      PHost(I)  = Pressures[I];
   }
   Kokkos::deep_copy(Pt, PtHost);
   Kokkos::deep_copy(P, PHost);
   Kokkos::parallel_for(
       "IceTemperatureConversion", N, KOKKOS_LAMBDA(int I) {
          Result(I) = Teos10Eos::calcTFromPt0Ice(Pt(I), P(I));
       });
   auto ResultHost =
       Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), Result);
   for (int I = 0; I < N; ++I) {
      const double Expected =
          gsw_t_from_pt0_ice(Temperatures[I], Pressures[I] * 1.0e-4);
      if (!isApproxGswDouble(ResultHost(I), Expected, 1e-10)) {
         ABORT_ERROR("Ice temperature conversion differs from GSW at index {}: "
                     "T={} expected {}",
                     I, ResultHost(I), Expected);
      }
   }
}

/// Compare in-situ ice properties against the host GSW functions.
void checkValueGswcIceProperties() {
   const double Temperatures[] = {-40.0, -10.0, -2.0, 0.0};
   const double Pressures[]    = {0.0, 1.0e7, 5.0e7, 1.0e8};
   constexpr int N             = 4 * 4;
   Kokkos::View<double *> T("IceTemperature", N);
   Kokkos::View<double *> P("IceEnthalpyPressure", N);
   Kokkos::View<double *> H("IceEnthalpy", N);
   Kokkos::View<double *> S("IceEntropy", N);
   Kokkos::View<double *> Cp("IceHeatCapacity", N);
   Kokkos::View<double *> G("IceGibbsEnergy", N);
   auto THost = Kokkos::create_mirror_view(T);
   auto PHost = Kokkos::create_mirror_view(P);
   int I      = 0;
   for (double Temperature : Temperatures)
      for (double Pressure : Pressures) {
         THost(I) = Temperature;
         PHost(I) = Pressure;
         ++I;
      }
   Kokkos::deep_copy(T, THost);
   Kokkos::deep_copy(P, PHost);
   Kokkos::parallel_for(
       "IceEnthalpy", N, KOKKOS_LAMBDA(int J) {
          H(J)  = Teos10Eos::calcEnthalpyIce(T(J), P(J));
          S(J)  = Teos10Eos::calcEntropyIce(T(J), P(J));
          Cp(J) = Teos10Eos::calcCpIce(T(J), P(J));
          G(J)  = Teos10Eos::calcGibbsIce(T(J), P(J));
       });
   auto HHost  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), H);
   auto SHost  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), S);
   auto CpHost = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), Cp);
   auto GHost  = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), G);
   for (I = 0; I < N; ++I) {
      const double Pdbar      = PHost(I) * 1.0e-4;
      const double HExpected  = gsw_enthalpy_ice(THost(I), Pdbar);
      const double SExpected  = gsw_entropy_ice(THost(I), Pdbar);
      const double CpExpected = gsw_cp_ice(THost(I), Pdbar);
      const double GExpected  = gsw_gibbs_ice(0, 0, THost(I), Pdbar);
      if (!isApproxGswDouble(HHost(I), HExpected, 1e-7) ||
          !isApproxGswDouble(SHost(I), SExpected, 1e-9) ||
          !isApproxGswDouble(CpHost(I), CpExpected, 1e-9) ||
          !isApproxGswDouble(GHost(I), GExpected, 1e-7)) {
         ABORT_ERROR("Ice properties differ from GSW at index {}: "
                     "H={} expected {}, S={} expected {}, Cp={} expected {}, "
                     "G={} expected {}",
                     I, HHost(I), HExpected, SHost(I), SExpected, CpHost(I),
                     CpExpected, GHost(I), GExpected);
      }
   }
}

/// Compare exact freezing temperatures and dilution coefficients with GSW.
void checkValueGswcFreezingExact() {
   const double Salinities[]   = {0.0, 1.0, 15.0, 35.0, 60.0, 120.0};
   const double Pressures[]    = {0.0, 1.0e7, 5.0e7, 1.0e8};
   const double AirFractions[] = {0.0, 0.5, 1.0};
   constexpr int N             = 6 * 4 * 3;
   Kokkos::View<double *> Sa("FreezingSalinity", N);
   Kokkos::View<double *> P("FreezingPressure", N);
   Kokkos::View<double *> Air("FreezingAirFraction", N);
   Kokkos::View<double *> T("ExactFreezingTemperature", N);
   Kokkos::View<double *> D("DilutionCoefficient", N);
   Kokkos::View<double *> TSa("FreezingSalinityDerivative", N);
   auto SaHost  = Kokkos::create_mirror_view(Sa);
   auto PHost   = Kokkos::create_mirror_view(P);
   auto AirHost = Kokkos::create_mirror_view(Air);
   int I        = 0;
   for (double S : Salinities)
      for (double Pressure : Pressures)
         for (double Fraction : AirFractions) {
            SaHost(I)  = S;
            PHost(I)   = Pressure;
            AirHost(I) = Fraction;
            ++I;
         }
   Kokkos::deep_copy(Sa, SaHost);
   Kokkos::deep_copy(P, PHost);
   Kokkos::deep_copy(Air, AirHost);
   Kokkos::parallel_for(
       "ExactFreezingTemperature", N, KOKKOS_LAMBDA(int J) {
          T(J)   = Teos10Eos::calcTFreezingExact(Sa(J), P(J), Air(J));
          D(J)   = Teos10Eos::calcDilutionCoefficientExact(Sa(J), T(J), P(J));
          TSa(J) = Teos10Eos::calcTFreezingSaExact(Sa(J), P(J), Air(J));
       });
   auto THost   = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), T);
   auto DHost   = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), D);
   auto TSaHost = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), TSa);
   for (I = 0; I < N; ++I) {
      const double Expected =
          gsw_t_freezing(SaHost(I), PHost(I) * 1.0e-4, AirHost(I));
      const double ExpectedD = gsw_dilution_coefficient_t_exact(
          SaHost(I), THost(I), PHost(I) * 1.0e-4);
      double ExpectedTSa;
      gsw_t_freezing_first_derivatives(SaHost(I), PHost(I) * 1.0e-4, AirHost(I),
                                       &ExpectedTSa, nullptr);
      if (!isApproxGswDouble(THost(I), Expected, 1e-10)) {
         ABORT_ERROR("Exact freezing temperature differs from GSW at index {}: "
                     "T={} expected {}",
                     I, THost(I), Expected);
      }
      if (!isApproxGswDouble(DHost(I), ExpectedD, 1e-10)) {
         ABORT_ERROR("Dilution coefficient differs from GSW at index {}: "
                     "D={} expected {}",
                     I, DHost(I), ExpectedD);
      }
      if (!isApproxGswDouble(TSaHost(I), ExpectedTSa, 1e-12)) {
         ABORT_ERROR("Freezing salinity derivative differs from GSW at index "
                     "{}: derivative={} expected {}",
                     I, TSaHost(I), ExpectedTSa);
      }
   }
}

/// Compare all equilibrium outputs, including GSW invalid and NaN results.
void checkValueGswcFrazilPropertiesPotentialPoly() {
   const double Salinities[] = {0.0, 1.0, 15.0, 30.0, 35.0, 60.0, 100.0, 120.0};
   const double Enthalpies[] = {-5000000.0, -400000.0, -100000.0, -10000.0,
                                -8000.0,    -5000.0,   0.0,       10000.0};
   const double Pressures[]  = {0.0, 1.0e7, 3.0e7, 3.5e7, 1.0e8};
   constexpr int N           = 8 * 8 * 5;
   Kokkos::View<double *> Sa("FrazilBulkSalinity", N);
   Kokkos::View<double *> H("FrazilBulkEnthalpy", N);
   Kokkos::View<double *> P("FrazilPressure", N);
   Kokkos::View<double *> SaResult("FrazilSalinity", N);
   Kokkos::View<double *> CtResult("FrazilTemperature", N);
   Kokkos::View<double *> WResult("FrazilIceFraction", N);
   auto SaHost = Kokkos::create_mirror_view(Sa);
   auto HHost  = Kokkos::create_mirror_view(H);
   auto PHost  = Kokkos::create_mirror_view(P);
   int I       = 0;
   for (double S : Salinities)
      for (double E : Enthalpies)
         for (double Pressure : Pressures) {
            SaHost(I) = S;
            HHost(I)  = E;
            PHost(I)  = Pressure;
            ++I;
         }
   Kokkos::deep_copy(Sa, SaHost);
   Kokkos::deep_copy(H, HHost);
   Kokkos::deep_copy(P, PHost);
   Kokkos::parallel_for(
       "FrazilPropertiesPotentialPoly", N, KOKKOS_LAMBDA(int J) {
          double S, T, W;
          Teos10Eos::calcFrazilPropertiesPotentialPoly(Sa(J), H(J), P(J), S, T,
                                                       W);
          SaResult(J) = S;
          CtResult(J) = T;
          WResult(J)  = W;
       });
   auto SaResultHost =
       Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), SaResult);
   auto CtResultHost =
       Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), CtResult);
   auto WResultHost =
       Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), WResult);
   for (I = 0; I < N; ++I) {
      double ExpectedSa, ExpectedCt, ExpectedW;
      gsw_frazil_properties_potential_poly(SaHost(I), HHost(I), PHost(I) * 1e-4,
                                           &ExpectedSa, &ExpectedCt,
                                           &ExpectedW);
      if (!matchesGswOutput(SaResultHost(I), ExpectedSa, 1e-9) ||
          !matchesGswOutput(CtResultHost(I), ExpectedCt, 1e-9) ||
          !matchesGswOutput(WResultHost(I), ExpectedW, 1e-9)) {
         ABORT_ERROR("Frazil properties differ from GSW at index {}: "
                     "SA={} expected {}, CT={} expected {}, W={} expected {}",
                     I, SaResultHost(I), ExpectedSa, CtResultHost(I),
                     ExpectedCt, WResultHost(I), ExpectedW);
      }
   }
}

/// Compare exact enthalpy inversion and frazil and melt equilibria with GSW.
void checkValueGswcFrazilExact() {
   const double Salinities[] = {0.0, 5.0, 35.0, 60.0};
   const double Enthalpies[] = {-400000.0, -100000.0, -10000.0,
                                0.0,       50000.0,   200000.0};
   const double Pressures[]  = {0.0, 1.0e7, 3.0e7, 1.0e8};
   constexpr int NSa         = 4;
   constexpr int NH          = 6;
   constexpr int NP          = 4;

   // Equilibrium from bulk salinity and enthalpy
   constexpr int N = NSa * NH * NP;
   Kokkos::View<double **> Input("ExactFrazilInput", N, 3);
   Kokkos::View<double **> Result("ExactFrazilResult", N, 4);
   auto InputHost = Kokkos::create_mirror_view(Input);
   int I          = 0;
   for (double Sa : Salinities)
      for (double H : Enthalpies)
         for (double P : Pressures) {
            InputHost(I, 0) = Sa;
            InputHost(I, 1) = H;
            InputHost(I, 2) = P;
            ++I;
         }
   Kokkos::deep_copy(Input, InputHost);
   Kokkos::parallel_for(
       "FrazilExact", N, KOKKOS_LAMBDA(int J) {
          const double Sa = Input(J, 0);
          const double H  = Input(J, 1);
          const double P  = Input(J, 2);
          double S, T, W;
          Result(J, 0) = Teos10Eos::calcCtFromEnthalpyExact(Sa, H, P);
          Teos10Eos::calcFrazilPropertiesExact(Sa, H, P, S, T, W);
          Result(J, 1) = S;
          Result(J, 2) = T;
          Result(J, 3) = W;
       });
   auto ResultHost =
       Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), Result);
   for (I = 0; I < N; ++I) {
      const double Sa    = InputHost(I, 0);
      const double H     = InputHost(I, 1);
      const double Pdbar = InputHost(I, 2) * 1.0e-4;
      double Expected[4];
      Expected[0] = gsw_ct_from_enthalpy_exact(Sa, H, Pdbar);
      gsw_frazil_properties(Sa, H, Pdbar, &Expected[1], &Expected[2],
                            &Expected[3]);
      for (int J = 0; J < 4; ++J) {
         if (!matchesGswOutput(ResultHost(I, J), Expected[J], 1e-9)) {
            ABORT_ERROR("Exact frazil result differs from GSW at state {}, "
                        "output {}: {} expected {}",
                        I, J, ResultHost(I, J), Expected[J]);
         }
      }
   }

   // Melting ice into seawater. CT offsets from the exact freezing CT include
   // 0.0 (on the GSW ct < ctf threshold) and 1e-6 (just off it).
   const double CtOffsets[]    = {-0.1, 0.0, 1.0e-6, 0.01, 2.0, 15.0};
   const double IceFractions[] = {0.0, 0.01, 0.25};
   constexpr int NCt           = 6;
   constexpr int NW            = 3;
   constexpr int NMelt         = NSa * NCt * NP * NW;
   // Below this distance from the freezing CT, a ~1e-13 K rounding difference
   // can flip the GSW validity check, so mismatches are logged, not fatal.
   constexpr double ThresholdTol = 1.0e-10;
   Kokkos::View<double **> MeltInput("ExactMeltInput", NMelt, 5);
   Kokkos::View<double **> MeltResult("ExactMeltResult", NMelt, 10);
   auto MeltInputHost = Kokkos::create_mirror_view(MeltInput);
   I                  = 0;
   for (double Sa : Salinities)
      for (int C = 0; C < NCt; ++C)
         for (int P = 0; P < NP; ++P)
            for (double W : IceFractions) {
               const double Pdbar  = Pressures[P] * 1.0e-4;
               MeltInputHost(I, 0) = Sa;
               MeltInputHost(I, 1) =
                   gsw_ct_freezing(Sa, Pdbar, 0.0) + CtOffsets[C];
               MeltInputHost(I, 2) = Pressures[P];
               MeltInputHost(I, 3) = W;
               // One ice temperature exactly at freezing (GSW invalid case)
               MeltInputHost(I, 4) = gsw_t_freezing(0.0, Pdbar, 0.0) -
                                     (C == 3 && P == 0 ? 0.0 : 0.1);
               ++I;
            }
   Kokkos::deep_copy(MeltInput, MeltInputHost);
   Kokkos::parallel_for(
       "MeltingIceExact", NMelt, KOKKOS_LAMBDA(int J) {
          const double Sa   = MeltInput(J, 0);
          const double Ct   = MeltInput(J, 1);
          const double P    = MeltInput(J, 2);
          const double WIce = MeltInput(J, 3);
          const double TIce = MeltInput(J, 4);
          double S, T, W;
          Teos10Eos::calcMeltingIceIntoSeawater(Sa, Ct, P, WIce, TIce, S, T, W);
          MeltResult(J, 0)    = S;
          MeltResult(J, 1)    = T;
          MeltResult(J, 2)    = W;
          const double SaBulk = (1.0 - WIce) * Sa;
          const double HBulk =
              (1.0 - WIce) * Teos10Eos::calcEnthalpyCtExact(Sa, Ct, P) +
              WIce * Teos10Eos::calcEnthalpyIce(TIce, P);
          MeltResult(J, 3) = Teos10Eos::calcCtFreezingExact(Sa, P, 0.0);
          MeltResult(J, 4) = Teos10Eos::calcTFreezingExact(0.0, P, 0.0);
          MeltResult(J, 5) = HBulk;
          MeltResult(J, 6) = Teos10Eos::calcEnthalpyCtExact(
              SaBulk, Teos10Eos::calcCtFreezingExact(SaBulk, P, 0.0), P);
          Teos10Eos::calcFrazilPropertiesExact(SaBulk, HBulk, P, S, T, W);
          MeltResult(J, 7) = S;
          MeltResult(J, 8) = T;
          MeltResult(J, 9) = W;
       });
   auto MeltResultHost =
       Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), MeltResult);
   for (I = 0; I < NMelt; ++I) {
      const double Sa    = MeltInputHost(I, 0);
      const double Ct    = MeltInputHost(I, 1);
      const double Pdbar = MeltInputHost(I, 2) * 1.0e-4;
      const double WIce  = MeltInputHost(I, 3);
      const double TIce  = MeltInputHost(I, 4);
      double Expected[3];
      gsw_melting_ice_into_seawater(Sa, Ct, Pdbar, WIce, TIce, &Expected[0],
                                    &Expected[1], &Expected[2]);
      const double HostCtFreeze = gsw_ct_freezing(Sa, Pdbar, 0.0);
      const bool OnThreshold    = std::abs(Ct - HostCtFreeze) < ThresholdTol;
      for (int J = 0; J < 3; ++J) {
         const double Actual = MeltResultHost(I, J);
         if (matchesGswOutput(Actual, Expected[J], 1e-9))
            continue;
         if (OnThreshold) {
            LOG_INFO("Melting ice at freezing threshold (|CT - CTf| = {:.3g}) "
                     "differs from GSW at state {}, output {}: {} expected {}",
                     std::abs(Ct - HostCtFreeze), I, J, Actual, Expected[J]);
            continue;
         }
         const double HostIceFreeze = gsw_t_freezing(0.0, Pdbar, 0.0);
         const double SaBulk        = (1.0 - WIce) * Sa;
         const double HBulk =
             (1.0 - WIce) * gsw_enthalpy_ct_exact(Sa, Ct, Pdbar) +
             WIce * gsw_enthalpy_ice(TIce, Pdbar);
         const double HFreeze = gsw_enthalpy_ct_exact(
             SaBulk, gsw_ct_freezing(SaBulk, Pdbar, 0.0), Pdbar);
         double BulkSa, BulkCt, BulkIce;
         gsw_frazil_properties(SaBulk, HBulk, Pdbar, &BulkSa, &BulkCt,
                               &BulkIce);
         LOG_ERROR("Melting ice diagnostics: SA={:.17g}, CT={:.17g}, "
                   "P={:.17g} Pa, ice fraction={:.17g}, ice T={:.17g}",
                   Sa, Ct, MeltInputHost(I, 2), WIce, TIce);
         LOG_ERROR("Freezing CT: device={:.17g}, GSW={:.17g}; ice T: "
                   "device={:.17g}, GSW={:.17g}",
                   MeltResultHost(I, 3), HostCtFreeze, MeltResultHost(I, 4),
                   HostIceFreeze);
         LOG_ERROR("Bulk enthalpy: device={:.17g}, GSW={:.17g}; "
                   "freezing enthalpy: device={:.17g}, GSW={:.17g}; "
                   "equilibrium device=({:.17g}, {:.17g}, {:.17g}), "
                   "GSW=({:.17g}, {:.17g}, {:.17g})",
                   MeltResultHost(I, 5), HBulk, MeltResultHost(I, 6), HFreeze,
                   MeltResultHost(I, 7), MeltResultHost(I, 8),
                   MeltResultHost(I, 9), BulkSa, BulkCt, BulkIce);
         ABORT_ERROR("Melting ice result differs from GSW at state {}, "
                     "output {}: {} expected {}",
                     I, J, Actual, Expected[J]);
      }
   }
}

// the main tests (all in one to have the same log):
// Single value test:
// --> test calls the external GSW-C library
// and compares the specific volume to the published value
// --> next compares the TEOS-10 specific volume and its three first
// derivatives against GSW-C over a range of states
// --> next checks those derivatives against centered finite differences of the
// Omega specific volume, which pins the unit conventions independently of GSW
// --> next compares the thermal expansion and haline contraction coefficients
// against GSW-C over the same range of states
// Full array tests:
// --> one tests the value on a Eos with linear option
// --> next checks the value on a Eos with linear displaced option
// --> next checks the value of the linear squared Brunt Vaisala Freq.
// calculation
// --> next checks the value on a Eos with TEOS-10 option
// --> next checks the value on a Eos with TEOS-10 displaced option
// --> next checks the value of the TOES-10 squared Brunt Vaisala Freq.
// calculation
// --> next checks the Absolute to Practical Salinity conversion against GSW-C
// --> last checks the specific volume derivatives for each of the three EOS
// options over the whole mesh
void eosTest(const std::string &MeshFile = "OmegaMesh.nc") {
   initEosTest(MeshFile);
   const auto &Mesh = HorzMesh::getDefault();

   checkValueGswcSpecVol();
   checkValueGswcN2();
   checkValueGswcCtFreezing();
   checkValueGswcCtFromPt();
   checkValueGswcPtFromCt();
   checkValueGswcTemperatureConversions();
   checkValueGswcIceEnthalpy();
   checkValueGswcTFromPt0Ice();
   checkValueGswcIceProperties();
   checkValueGswcFreezingExact();
   checkValueGswcFrazilPropertiesPotentialPoly();
   checkValueGswcFrazilExact();
   checkValueGswcSpecVolDerivs();
   checkFiniteDiffSpecVolDerivs();
   checkValueGswcAlphaBeta();

   testEosLinear();
   testEosLinearDisplaced();
   testEosConstant();
   testDepthMeanSpecificVolume();
   testBruntVaisalaFreqSqLinear();
   testEosTeos10();
   testEosTeos10Displaced();
   testBruntVaisalaFreqSqTeos10();
   testCalcCtFreezing();
   testNegativeSalinityTeos10();
   testSalinityConversion();
   testEosTeos10Derivs();
   testEosLinearDerivs();
   testEosConstantDerivs();

   finalizeEosTest();

   return;
}

// The test driver for Eos testing
int main(int argc, char *argv[]) {

   MPI_Init(&argc, &argv);
   Kokkos::initialize(argc, argv);
   Pacer::initialize(MPI_COMM_WORLD);
   Pacer::setPrefix("Omega:");

   eosTest();

   LOG_INFO("------ EOS Unit Tests Successful ------");

   Pacer::finalize();
   Kokkos::finalize();
   MPI_Barrier(MPI_COMM_WORLD);
   MPI_Finalize();

   // If we made it here, test is successful
   return 0;

} // end of main
//===-----------------------------------------------------------------------===/
