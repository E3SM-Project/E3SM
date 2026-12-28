//===-- SplitExplicitInit.cpp - split-explicit initialization --*- C++ -*-===//
//
// Utilities for initializing split-explicit time stepping state.
//
//===----------------------------------------------------------------------===//

#include "SplitExplicitInit.h"
#include "Config.h"
#include "Error.h"
#include "GlobalConstants.h"
#include "Logging.h"
#include "MathUtils.h"
#include "OmegaKokkos.h"

#include <algorithm>
#include <cmath>
#include <exception>

namespace OMEGA {

//------------------------------------------------------------------------------
SplitExplicitConfig
SplitExplicitInit::readConfigOptions(const TimeInterval &TimeStep,
                                     bool IsUnsplit) {

   SplitExplicitConfig SEConfig;

   Config *OmegaConfig = Config::getOmegaConfig();
   Config TimeIntConfig("TimeIntegration");
   Error Err = OmegaConfig->get(TimeIntConfig);
   CHECK_ERROR_ABORT(Err, "TimeIntegration group not found in Config");

   Config ModeSplitShareConfig("ModeSplitShare");
   Error ShareErr = TimeIntConfig.get(ModeSplitShareConfig);
   CHECK_ERROR_ABORT(ShareErr,
                     "TimeIntegration::ModeSplitShare group not found in "
                     "Config; it is required by the split time steppers");

   // Resolve barotropic halo width
   Config DecompConfig("Decomp");
   Error DecompErr = OmegaConfig->get(DecompConfig);
   CHECK_ERROR_ABORT(DecompErr,
                     "SplitExplicitInit: Decomp group not found in Config");
   I4 HaloWidth;
   DecompErr = DecompConfig.get("HaloWidth", HaloWidth);
   CHECK_ERROR_ABORT(DecompErr,
                     "SplitExplicitInit: HaloWidth not found in Decomp Config");

   std::string BarotropicHaloWidthStr = "Auto";
   ModeSplitShareConfig.get("BarotropicHaloWidth", BarotropicHaloWidthStr);

   I4 &BarotropicHaloWidth = SEConfig.BarotropicHaloWidth;
   if (BarotropicHaloWidthStr == "Auto") {
#ifdef OMEGA_TARGET_DEVICE
      BarotropicHaloWidth = IsUnsplit ? HaloWidth : 8 * HaloWidth;
#else
      BarotropicHaloWidth = HaloWidth;
#endif
   } else {
      std::size_t ParsedLength = 0;
      try {
         BarotropicHaloWidth = std::stoi(BarotropicHaloWidthStr, &ParsedLength);
      } catch (const std::exception &) {
         ABORT_ERROR("BarotropicHaloWidth must be Auto or an integer, got '{}'",
                     BarotropicHaloWidthStr);
      }
      if (ParsedLength != BarotropicHaloWidthStr.size()) {
         ABORT_ERROR("BarotropicHaloWidth must be Auto or an integer, got '{}'",
                     BarotropicHaloWidthStr);
      }
   }
   OMEGA_REQUIRE(
       BarotropicHaloWidth >= HaloWidth,
       "BarotropicHaloWidth must be greater or equal to HaloWidth, got {}",
       BarotropicHaloWidth);

   // For the unsplit schemes, SplitFactor is 0.
   if (IsUnsplit) {
      SEConfig.SplitFactor = 0._Real;
   }

   if (!IsUnsplit) {
      std::string BtrTimeStepperStr;
      if (ModeSplitShareConfig.get("BtrTimeStepper", BtrTimeStepperStr)
              .isSuccess()) {
         SEConfig.BtrTimeStepper = getBtrTimeStepperFromStr(BtrTimeStepperStr);
      }

      std::string BtrTimeStepStr;
      Error BtrErr = ModeSplitShareConfig.get("BtrTimeStep", BtrTimeStepStr);
      CHECK_ERROR_ABORT(BtrErr,
                        "TimeIntegration::ModeSplitShare::BtrTimeStep not "
                        "found in Config; it is required by SplitExplicitRK2");
      SEConfig.BtrTimeStep = TimeInterval(BtrTimeStepStr);
   }

   I4 NTimeStepIteration = SEConfig.NTimeStepIteration;
   if (ModeSplitShareConfig.get("NTimeStepIteration", NTimeStepIteration)
           .isSuccess()) {
      if (NTimeStepIteration < 1) {
         ABORT_ERROR("NTimeStepIteration must be greater than zero");
      }
      SEConfig.NTimeStepIteration = NTimeStepIteration;
   }

   I4 NBclCoriolisIteration = SEConfig.NBclCoriolisIteration;
   if (ModeSplitShareConfig.get("NBclCoriolisIteration", NBclCoriolisIteration)
           .isSuccess()) {
      if (NBclCoriolisIteration < 1) {
         ABORT_ERROR("NBclCoriolisIteration must be greater than zero");
      }
      SEConfig.NBclCoriolisIteration = NBclCoriolisIteration;
   }

   ModeSplitShareConfig.get("ReinitSplitVelocity",
                            SEConfig.ReinitSplitVelocity);

   // For the unsplit schemes, the linear Coriolis iteration is 1.
   if (IsUnsplit) {
      SEConfig.NBclCoriolisIteration = 1;
   }

   // Report the resolved options
   R8 TimeStepSeconds;
   TimeStep.get(TimeStepSeconds, TimeUnits::Seconds);

   if (IsUnsplit) {
      LOG_INFO("UnsplitRK2: NTimeStepIteration={}, TimeStep={} s",
               SEConfig.NTimeStepIteration, TimeStepSeconds);
   } else {
      SEConfig.NBtrSubcycles =
          computeSubcycleCount(TimeStep, SEConfig.BtrTimeStep);

      R8 BtrTimeStepSeconds;
      SEConfig.BtrTimeStep.get(BtrTimeStepSeconds, TimeUnits::Seconds);
      LOG_INFO("SplitExplicitRK2: TimeStep={} s, BtrTimeStep={} s, "
               "NBtrSubcycles={}, BtrDt={} s, NTimeStepIteration={}, "
               "NBclCoriolisIteration={}, BarotropicHaloWidth={}",
               TimeStepSeconds, BtrTimeStepSeconds, SEConfig.NBtrSubcycles,
               TimeStepSeconds / SEConfig.NBtrSubcycles,
               SEConfig.NTimeStepIteration, SEConfig.NBclCoriolisIteration,
               SEConfig.BarotropicHaloWidth);
   }

   return SEConfig;
}

//------------------------------------------------------------------------------
SplitExplicitBarotropicStepperType
SplitExplicitInit::getBtrTimeStepperFromStr(const std::string &InString) {

   if (InString == "Predictor-Corrector") {
      return SplitExplicitBarotropicStepperType::PredictorCorrector;
   }

   ABORT_ERROR("BtrTimeStepper should be 'Predictor-Corrector' but got {}",
               InString);
   return SplitExplicitBarotropicStepperType::Invalid;
}

//------------------------------------------------------------------------------
I4 SplitExplicitInit::computeSubcycleCount(const TimeInterval &TimeStep,
                                           const TimeInterval &BtrTimeStep) {

   R8 TimeStepSeconds;
   R8 BtrTimeStepSeconds;
   TimeStep.get(TimeStepSeconds, TimeUnits::Seconds);
   BtrTimeStep.get(BtrTimeStepSeconds, TimeUnits::Seconds);

   if (BtrTimeStepSeconds <= 0.) {
      ABORT_ERROR("BtrTimeStep must be greater than zero");
   }

   if (BtrTimeStepSeconds >= TimeStepSeconds) {
      ABORT_ERROR("BtrTimeStep ({} s) must be smaller than the baroclinic "
                  "TimeStep ({} s) so that the barotropic mode is subcycled",
                  BtrTimeStepSeconds, TimeStepSeconds);
   }

   return std::max<I4>(
       1, static_cast<I4>(Math::ceil(TimeStepSeconds / BtrTimeStepSeconds)));
}

//------------------------------------------------------------------------------
void SplitExplicitInit::allocateScratch(SplitExplicitScratch &Scratch,
                                        const Decomp *DefDecomp,
                                        const Decomp *BarotropicDecomp,
                                        const VertCoord *VCoord,
                                        const std::string &Name) {

   if (!DefDecomp)
      LOG_CRITICAL("Invalid default decomp");
   if (!BarotropicDecomp)
      LOG_CRITICAL("Invalid barotropic decomp");
   if (!VCoord)
      LOG_CRITICAL("Invalid vertical coordinate");

   Scratch.NormalBarotropicVelocitySubcycleCur =
       Array1DReal("NormalBarotropicVelocitySubcycleCur" + Name,
                   BarotropicDecomp->NEdgesSize);
   Scratch.NormalBarotropicVelocitySubcyclePre =
       Array1DReal("NormalBarotropicVelocitySubcyclePre" + Name,
                   BarotropicDecomp->NEdgesSize);
   Scratch.NormalBarotropicVelocitySubcycleCor =
       Array1DReal("NormalBarotropicVelocitySubcycleCor" + Name,
                   BarotropicDecomp->NEdgesSize);
   Scratch.BarotropicPressureAnomalySubcycleCur =
       Array1DReal("BarotropicPressureAnomalySubcycleCur" + Name,
                   BarotropicDecomp->NCellsSize);
   Scratch.BarotropicPressureAnomalySubcyclePre =
       Array1DReal("BarotropicPressureAnomalySubcyclePre" + Name,
                   BarotropicDecomp->NCellsSize);
   Scratch.BarotropicPressureAnomalySubcycleCor =
       Array1DReal("BarotropicPressureAnomalySubcycleCor" + Name,
                   BarotropicDecomp->NCellsSize);
   Scratch.BarotropicForcing =
       Array1DReal("BarotropicForcing" + Name, BarotropicDecomp->NEdgesSize);
   Scratch.BarotropicFlux =
       Array1DReal("BarotropicFlux" + Name, BarotropicDecomp->NEdgesSize);
   Scratch.BaroclinicPseudoThicknessEdge = Array1DReal(
       "BaroclinicPseudoThicknessEdge" + Name, BarotropicDecomp->NEdgesSize);
   Scratch.IterVelocityTend = Array2DReal(
       "IterVelocityTend" + Name, DefDecomp->NEdgesSize, VCoord->NVertLayers);
   Scratch.TransportVelocityAdd =
       Array2DReal("TransportVelocityAdd" + Name, DefDecomp->NEdgesSize,
                   VCoord->NVertLayers);
   Scratch.EdgeMask =
       Array1DReal("EdgeMask" + Name, BarotropicDecomp->NEdgesSize);

   if (DefDecomp != BarotropicDecomp) {
      Scratch.DepthMeanSpecificVolume = Array1DReal(
          "DepthMeanSpecificVolume" + Name, BarotropicDecomp->NCellsSize);
      Scratch.AreaCell =
          Array1DReal("AreaCell" + Name, BarotropicDecomp->NCellsSize);
      Scratch.EdgeSignOnCell =
          Array2DReal("EdgeSignOnCell" + Name, BarotropicDecomp->NCellsSize,
                      BarotropicDecomp->MaxEdges);
      Scratch.DcEdge =
          Array1DReal("DcEdge" + Name, BarotropicDecomp->NEdgesSize);
      Scratch.DvEdge =
          Array1DReal("DvEdge" + Name, BarotropicDecomp->NEdgesSize);
      Scratch.FEdge = Array1DReal("FEdge" + Name, BarotropicDecomp->NEdgesSize);
      Scratch.WeightsOnEdge =
          Array2DReal("WeightsOnEdge" + Name, BarotropicDecomp->NEdgesSize,
                      BarotropicDecomp->MaxEdges2);
      Scratch.MinLayerEdgeBot =
          Array1DI4("MinLayerEdgeBot" + Name, BarotropicDecomp->NEdgesSize);
      Scratch.MaxLayerEdgeTop =
          Array1DI4("MaxLayerEdgeTop" + Name, BarotropicDecomp->NEdgesSize);
   }

   parallelFor(
       "initializeCell1D", {BarotropicDecomp->NCellsAll},
       KOKKOS_LAMBDA(I4 ICell) {
          Scratch.BarotropicPressureAnomalySubcycleCur(ICell) = 0._Real;
          Scratch.BarotropicPressureAnomalySubcyclePre(ICell) = 0._Real;
          Scratch.BarotropicPressureAnomalySubcycleCor(ICell) = 0._Real;
       });

   parallelFor(
       "initializeEdge1D", {BarotropicDecomp->NEdgesAll},
       KOKKOS_LAMBDA(I4 IEdge) {
          Scratch.NormalBarotropicVelocitySubcycleCur(IEdge) = 0._Real;
          Scratch.NormalBarotropicVelocitySubcyclePre(IEdge) = 0._Real;
          Scratch.NormalBarotropicVelocitySubcycleCor(IEdge) = 0._Real;
          Scratch.BarotropicForcing(IEdge)                   = 0._Real;
          Scratch.BarotropicFlux(IEdge)                      = 0._Real;
          Scratch.BaroclinicPseudoThicknessEdge(IEdge)       = 0._Real;
       });

   deepCopy(Scratch.IterVelocityTend, 0.);
   deepCopy(Scratch.TransportVelocityAdd, 0.);
}

//------------------------------------------------------------------------------
void SplitExplicitInit::transferMeshArrays(SplitExplicitScratch &Scratch,
                                           const HorzMesh *Mesh,
                                           const VertCoord *VCoord,
                                           const Decomp *BarotropicDecomp,
                                           Halo *BarotropicHalo) {

   if (!Mesh)
      LOG_CRITICAL("Invalid mesh");
   if (!VCoord)
      LOG_CRITICAL("Invalid vertical coordinate");
   if (!BarotropicDecomp)
      LOG_CRITICAL("Invalid barotropic decomposition");
   if (!BarotropicHalo)
      LOG_CRITICAL("Invalid barotropic halo");

   bool FastPath = BarotropicDecomp == Mesh->getDecomp();

   // Set 1D edge mask for barotropic solve
   OMEGA_SCOPE(BtrEdgeMask, Scratch.EdgeMask);
   OMEGA_SCOPE(DefEdgeMask, VCoord->EdgeMask);
   OMEGA_SCOPE(MinLayerEdgeBot, VCoord->MinLayerEdgeBot);
   OMEGA_SCOPE(MaxLayerEdgeTop, VCoord->MaxLayerEdgeTop);
   parallelFor(
       {FastPath ? BarotropicDecomp->NEdgesAll : BarotropicDecomp->NEdgesOwned},
       KOKKOS_LAMBDA(int IEdge) {
          const int KMin = MinLayerEdgeBot(IEdge);
          if (MaxLayerEdgeTop(IEdge) >= KMin) {
             BtrEdgeMask(IEdge) = DefEdgeMask(IEdge, KMin);
          }
       });

   if (FastPath) {
      Scratch.AreaCell        = Mesh->AreaCell;
      Scratch.EdgeSignOnCell  = Mesh->EdgeSignOnCell;
      Scratch.DcEdge          = Mesh->DcEdge;
      Scratch.DvEdge          = Mesh->DvEdge;
      Scratch.FEdge           = Mesh->FEdge;
      Scratch.WeightsOnEdge   = Mesh->WeightsOnEdge;
      Scratch.MinLayerEdgeBot = VCoord->MinLayerEdgeBot;
      Scratch.MaxLayerEdgeTop = VCoord->MaxLayerEdgeTop;
      return;
   }

   const auto OwnedCellRange = std::make_pair(0, BarotropicDecomp->NCellsOwned);
   const auto OwnedEdgeRange = std::make_pair(0, BarotropicDecomp->NEdgesOwned);

   deepCopy(Kokkos::subview(Scratch.AreaCell, OwnedCellRange),
            Kokkos::subview(Mesh->AreaCell, OwnedCellRange));
   deepCopy(
       Kokkos::subview(Scratch.EdgeSignOnCell, OwnedCellRange, Kokkos::ALL),
       Kokkos::subview(Mesh->EdgeSignOnCell, OwnedCellRange, Kokkos::ALL));
   deepCopy(Kokkos::subview(Scratch.DcEdge, OwnedEdgeRange),
            Kokkos::subview(Mesh->DcEdge, OwnedEdgeRange));
   deepCopy(Kokkos::subview(Scratch.DvEdge, OwnedEdgeRange),
            Kokkos::subview(Mesh->DvEdge, OwnedEdgeRange));
   deepCopy(Kokkos::subview(Scratch.FEdge, OwnedEdgeRange),
            Kokkos::subview(Mesh->FEdge, OwnedEdgeRange));
   deepCopy(Kokkos::subview(Scratch.WeightsOnEdge, OwnedEdgeRange, Kokkos::ALL),
            Kokkos::subview(Mesh->WeightsOnEdge, OwnedEdgeRange, Kokkos::ALL));
   deepCopy(Kokkos::subview(Scratch.MinLayerEdgeBot, OwnedEdgeRange),
            Kokkos::subview(VCoord->MinLayerEdgeBot, OwnedEdgeRange));
   deepCopy(Kokkos::subview(Scratch.MaxLayerEdgeTop, OwnedEdgeRange),
            Kokkos::subview(VCoord->MaxLayerEdgeTop, OwnedEdgeRange));

   BarotropicHalo->exchangeFullArrayHalo(Scratch.AreaCell, OnCell);
   BarotropicHalo->exchangeFullArrayHalo(Scratch.EdgeSignOnCell, OnCell);
   BarotropicHalo->exchangeFullArrayHalo(Scratch.DcEdge, OnEdge);
   BarotropicHalo->exchangeFullArrayHalo(Scratch.DvEdge, OnEdge);
   BarotropicHalo->exchangeFullArrayHalo(Scratch.FEdge, OnEdge);
   BarotropicHalo->exchangeFullArrayHalo(Scratch.EdgeMask, OnEdge);
   BarotropicHalo->exchangeFullArrayHalo(Scratch.WeightsOnEdge, OnEdge);
   BarotropicHalo->exchangeFullArrayHalo(Scratch.MinLayerEdgeBot, OnEdge);
   BarotropicHalo->exchangeFullArrayHalo(Scratch.MaxLayerEdgeTop, OnEdge);
}

//------------------------------------------------------------------------------
void SplitExplicitInit::computeVelocitySplit(OceanState *State,
                                             const HorzMesh *Mesh,
                                             const VertCoord *VCoord,
                                             I4 TimeLevel) {

   if (!State)
      LOG_CRITICAL("Invalid State");

   Array2DReal NormalVelocity  = State->getNormalVelocity(TimeLevel);
   Array2DReal PseudoThickness = State->getPseudoThickness(TimeLevel);
   Array2DReal NormalBaroclinicVelocity =
       State->getNormalBaroclinicVelocity(TimeLevel);
   Array1DReal NormalBarotropicVelocity =
       State->getNormalBarotropicVelocity(TimeLevel);

   OMEGA_SCOPE(CellsOnEdge, Mesh->CellsOnEdge);
   OMEGA_SCOPE(MinLayerEdgeBot, VCoord->MinLayerEdgeBot);
   OMEGA_SCOPE(MaxLayerEdgeTop, VCoord->MaxLayerEdgeTop);
   OMEGA_SCOPE(MinLayerEdgeTop, VCoord->MinLayerEdgeTop);
   OMEGA_SCOPE(MaxLayerEdgeBot, VCoord->MaxLayerEdgeBot);
   OMEGA_SCOPE(EdgeMask, VCoord->EdgeMask);

   deepCopy(NormalBaroclinicVelocity, 0.);
   deepCopy(NormalBarotropicVelocity, 0.);

   parallelForOuter(
       "SplitVelocity", {Mesh->NEdgesAll},
       KOKKOS_LAMBDA(I4 IEdge, const TeamMember &Team) {
          const I4 KMin = MinLayerEdgeBot(IEdge);
          const I4 KMax = MaxLayerEdgeTop(IEdge);
          const I4 KTop = MinLayerEdgeTop(IEdge);
          const I4 KBot = MaxLayerEdgeBot(IEdge);

          Real BarotropicVelocity = 0._Real;

          if (KMax >= KMin) {
             const I4 Cell0 = CellsOnEdge(IEdge, 0);
             const I4 Cell1 = CellsOnEdge(IEdge, 1);

             Real ThicknessSum = 0._Real;
             Real FluxSum      = 0._Real;

             parallelReduceInner(
                 Team, Range{KMin, KMax},
                 INNER_LAMBDA(const int K, Real &ThickAccum, Real &FluxAccum) {
                    const Real ThickEdge =
                        0.5_Real *
                        (PseudoThickness(Cell0, K) + PseudoThickness(Cell1, K));

                    ThickAccum += ThickEdge;
                    FluxAccum += ThickEdge * NormalVelocity(IEdge, K);
                 },
                 ThicknessSum, FluxSum);

             BarotropicVelocity = FluxSum / ThicknessSum;

             singleInner(
                 Team, INNER_LAMBDA() {
                    NormalBarotropicVelocity(IEdge) =
                        BarotropicVelocity * EdgeMask(IEdge, KMin);
                 });

          } else {

             singleInner(
                 Team,
                 INNER_LAMBDA() { NormalBarotropicVelocity(IEdge) = 0._Real; });
          }

          parallelForInner(
              Team, Range{KTop, KBot}, INNER_LAMBDA(const int K) {
                 NormalBaroclinicVelocity(IEdge, K) =
                     NormalVelocity(IEdge, K) - BarotropicVelocity;
              });
       });
}

//------------------------------------------------------------------------------
void SplitExplicitInit::computeUnsplitVelocitySplit(OceanState *State,
                                                    const HorzMesh *Mesh,
                                                    const VertCoord *VCoord,
                                                    I4 CurLevel, I4 NextLevel) {

   if (!State)
      LOG_CRITICAL("Invalid State");

   Array2DReal NormalVelocityCur = State->getNormalVelocity(CurLevel);
   Array2DReal NormalVelocityNew = State->getNormalVelocity(NextLevel);
   Array2DReal NormalBaroclinicVelocityCur =
       State->getNormalBaroclinicVelocity(CurLevel);
   Array2DReal NormalBaroclinicVelocityNew =
       State->getNormalBaroclinicVelocity(NextLevel);
   Array1DReal NormalBarotropicVelocityCur =
       State->getNormalBarotropicVelocity(CurLevel);
   Array1DReal NormalBarotropicVelocityNew =
       State->getNormalBarotropicVelocity(NextLevel);

   deepCopy(NormalBaroclinicVelocityCur, 0.);
   deepCopy(NormalBaroclinicVelocityNew, 0.);

   deepCopy(NormalBarotropicVelocityCur, 0.);
   deepCopy(NormalBarotropicVelocityNew, 0.);

   OMEGA_SCOPE(MinLayerEdgeBot, VCoord->MinLayerEdgeBot);
   OMEGA_SCOPE(MaxLayerEdgeTop, VCoord->MaxLayerEdgeTop);

   parallelForOuter(
       "UnsplitVelocity", {Mesh->NEdgesAll},
       KOKKOS_LAMBDA(I4 IEdge, const TeamMember &Team) {
          const I4 KMin = MinLayerEdgeBot(IEdge);
          const I4 KMax = MaxLayerEdgeTop(IEdge);

          parallelForInner(
              Team, Range{KMin, KMax}, INNER_LAMBDA(I4 K) {
                 NormalBaroclinicVelocityCur(IEdge, K) =
                     NormalVelocityCur(IEdge, K);
                 NormalBaroclinicVelocityNew(IEdge, K) =
                     NormalVelocityNew(IEdge, K);
              });
       });
}

//------------------------------------------------------------------------------
void SplitExplicitInit::initializeBarotropicPressure(
    SplitExplicitScratch &Scratch, OceanState *State, const HorzMesh *Mesh,
    const VertCoord *VCoord, I4 TimeLevel) {

   if (!State)
      LOG_CRITICAL("Invalid State");
   if (!Mesh)
      LOG_CRITICAL("Invalid mesh");
   if (!VCoord)
      LOG_CRITICAL("Invalid vertical coordinate");

   Array1DReal BtrPressAnomaly = State->getBarotropicPressureAnomaly(TimeLevel);
   Array1DReal SurfacePressure = VCoord->SurfacePressure;
   Array2DReal PressureInterface = VCoord->PressureInterface;
   Array1DReal BottomGeomDepth   = VCoord->BottomGeomDepth;
   OMEGA_SCOPE(MaxLayerCell, VCoord->MaxLayerCell);

   parallelFor(
       "initializeBarotropicPressure", {Mesh->NCellsAll},
       KOKKOS_LAMBDA(int ICell) {
          const I4 KMax = MaxLayerCell(ICell);

          const Real Pressure =
              PressureInterface(ICell, KMax + 1) - SurfacePressure(ICell);
          BtrPressAnomaly(ICell) =
              Pressure - RhoSw * Gravity * BottomGeomDepth(ICell);
          Scratch.BarotropicPressureAnomalySubcycleCur(ICell) =
              BtrPressAnomaly(ICell);
          Scratch.BarotropicPressureAnomalySubcyclePre(ICell) =
              BtrPressAnomaly(ICell);
          Scratch.BarotropicPressureAnomalySubcycleCor(ICell) =
              BtrPressAnomaly(ICell);
       });
}

} // namespace OMEGA
