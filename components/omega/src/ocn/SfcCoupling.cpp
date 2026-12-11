#include "SfcCoupling.h"
#include "Eos.h"
#include "Error.h"
#include "Frazil.h"
#include "GlobalConstants.h"
#include "Halo.h"
#include "HorzOperators.h"
#include "Logging.h"
#include "MathUtils.h"
#include "OceanState.h"
#include "OmegaKokkos.h"
#include "Tracers.h"
#include "VertCoord.h"

namespace OMEGA {

namespace {

// Welford's online algorithm for computing a running average
KOKKOS_INLINE_FUNCTION Real updateAverage(const Real OldAvg,
                                          const Real NewValue,
                                          const I4 NAccumSteps) {
   return OldAvg + (NewValue - OldAvg) / (NAccumSteps + 1);
}

KOKKOS_INLINE_FUNCTION Real pressureAdjustedSsh(const Real Ssh,
                                                const Real SurfacePressure) {
   return Ssh + SurfacePressure / (Gravity * RhoSw);
}

} // anonymous namespace

// create the static class member
SfcCoupling *SfcCoupling::DefaultSfcCoupling = nullptr;
std::map<std::string, std::unique_ptr<SfcCoupling>> SfcCoupling::AllSfcCoupling;

// Initialize the surface coupling.
void SfcCoupling::init(const CouplingInitParams &Params) {

   // Retrieve the default halo, horizontal mesh and timestepper
   Halo *DefMeshHalo = Halo::getDefault();
   OMEGA_REQUIRE(DefMeshHalo, "Null default Halo pointer in SfcCoupling::init");
   HorzMesh *DefHorzMesh = HorzMesh::getDefault();
   OMEGA_REQUIRE(DefHorzMesh,
                 "Null default HorzMesh pointer in SfcCoupling::init");
   auto *DefTimeStepper = TimeStepper::getDefault();
   OMEGA_REQUIRE(DefTimeStepper,
                 "Null default TimeStepper pointer in SfcCoupling::init");

   TimeInterval OcnTimeStep = DefTimeStepper->getTimeStep();
   TimeInterval CplTimeStep = Params.CouplingTimeStep;

   R8 CplTimeStepSeconds, OcnTimeStepSeconds;
   CplTimeStep.get(CplTimeStepSeconds, TimeUnits::Seconds);
   OcnTimeStep.get(OcnTimeStepSeconds, TimeUnits::Seconds);

   if (CplTimeStepSeconds < OcnTimeStepSeconds) {
      LOG_ERROR("Coupling interval is: {} (seconds)", CplTimeStepSeconds);
      LOG_ERROR("Ocean timestep is:    {} (seconds)", OcnTimeStepSeconds);
      ABORT_ERROR(
          "The ocean timestep cannot be longer than the coupling interval.");
   }

   if (std::fmod(CplTimeStepSeconds, OcnTimeStepSeconds) > 1e-10) {
      LOG_ERROR("Coupling interval is: {} (seconds)", CplTimeStepSeconds);
      LOG_ERROR("Ocean timestep is:    {} (seconds)", OcnTimeStepSeconds);
      ABORT_ERROR(
          "Coupling interval must be evenly divisible by the ocean timestep.");
   }

   // Create the default surface coupling object and set pointer to it
   SfcCoupling::DefaultSfcCoupling = SfcCoupling::create(
       "Default", Params, DefHorzMesh, DefMeshHalo, DefTimeStepper);
}

// Look up a coupler field index; aborts if missing or out of range
int SfcCoupling::findIdx(const std::map<std::string, int> &Map,
                         const std::string &Name, int NFields) {
   auto It = Map.find(Name);
   OMEGA_REQUIRE(It != Map.end(), "SfcCoupling: no index for {}", Name);
   OMEGA_REQUIRE(It->second >= 0 && It->second < NFields,
                 "SfcCoupling: index {} for {} out of range", It->second, Name);
   return It->second;
}

// Construct a new surface coupling object
SfcCoupling::SfcCoupling(const std::string &Name_,
                         const CouplingInitParams &Params,
                         const HorzMesh *Mesh_, Halo *MeshHalo_,
                         TimeStepper *Stepper)
    : Name(Name_), Mesh(Mesh_), MeshHalo(MeshHalo_),
      NCellsOwned(Mesh->NCellsOwned), NEdgesAll(Mesh->NEdgesAll),
      NCouplerImports(Params.NCouplerImports),
      NCouplerExports(Params.NCouplerExports), Layout(Params.Layout),
      StepperClock(Stepper->getClock()),
      AvgSfcTemperature("AvgSfcTemperature", NCellsOwned),
      AvgSfcSalinity("AvgSfcSalinity", NCellsOwned),
      MeltPotentialFlux("MeltPotentialFlux", NCellsOwned),
      AvgFrazilMassFlux("AvgFrazilMassFlux", NCellsOwned),
      AvgFrazilSaltFlux("AvgFrazilSaltFlux", NCellsOwned),
      AvgFrazilEnergyFlux("AvgFrazilEnergyFlux", NCellsOwned),
      AvgSfcNormalVelocity("AvgSfcNormalVelocity", Mesh->NEdgesSize),
      AvgSfcSshGrad("AvgSfcSshGrad", Mesh->NEdgesSize),
      AvgExtraEnergy("AvgExtraEnergy", NCellsOwned),
      ReconZonalScratch("ReconZonalScratch", NCellsOwned),
      ReconMeridScratch("ReconMeridScratch", NCellsOwned) {

   NAccumSteps = 0;
   // Initialized to -1 so the initial call to exportToCoupler in ocnInit2
   // sets it to 0 and only the subsequent full coupling intervals are counted.
   NIntervals = -1;

   Params.CouplingTimeStep.get(CouplingTimeStepSeconds, TimeUnits::Seconds);

   // Allocate variables on stack for creating the CouplingAlarm
   std::string AlarmName = "CouplingAlarm";
   TimeInstant StartTime = Stepper->getStartTime();

   // Avoid alarm name collisions on the shared clock for non-default instances
   if (Name_ != "Default")
      AlarmName += Name_;

   CouplingAlarm = Alarm(AlarmName, Params.CouplingTimeStep, StartTime);
   StepperClock->attachAlarm(&CouplingAlarm);

   for (int F = 0; F < NImport; ++F)
      ImportIdx[F] =
          findIdx(Params.ImportIdxMap, ImportNames[F], NCouplerImports);
   for (int F = 0; F < NExport; ++F)
      ExportIdx[F] =
          findIdx(Params.ExportIdxMap, ExportNames[F], NCouplerExports);

   // Kokkos views created with a label are zero-initialized by default.
   // We reset the fields here anyway to be explicit about the fact that the
   // accumulators need to begin a coupling interval with all zeros.
   resetAccumulators();
}

// Create a new surface coupling object by calling the constructor and storing
// it in the AllSfcCoupling map
SfcCoupling *SfcCoupling::create(const std::string &Name,
                                 const CouplingInitParams &Params,
                                 const HorzMesh *Mesh, Halo *MeshHalo,
                                 TimeStepper *Stepper) {

   OMEGA_REQUIRE(Mesh,
                 "Null HorzMesh pointer in SfcCoupling::create with Name = {}",
                 Name);
   OMEGA_REQUIRE(MeshHalo,
                 "Null Halo pointer in SfcCoupling::create with Name = {}",
                 Name);
   OMEGA_REQUIRE(
       Stepper,
       "Null TimeStepper pointer in SfcCoupling::create with Name = {}", Name);

   // Check to see if a surface coupling of the same name already exists
   if (AllSfcCoupling.find(Name) != AllSfcCoupling.end()) {
      LOG_ERROR("Attempted to create a SfcCoupling with name {}, but a "
                "SfcCoupling with that name already exists",
                Name);
      return nullptr;
   }

   // create a new surface coupling on the heap and store it in the map of
   // unique_ptrs, which will manage its lifetime
   auto *NewSfcCoupling =
       new SfcCoupling(Name, Params, Mesh, MeshHalo, Stepper);
   AllSfcCoupling.emplace(Name, NewSfcCoupling);

   return NewSfcCoupling;
} // end SfcCoupling create

// Get the default surface coupling object
SfcCoupling *SfcCoupling::getDefault() {
   return SfcCoupling::DefaultSfcCoupling;
}

// Get a surface coupling object by name
SfcCoupling *SfcCoupling::get(const std::string Name) {
   // look for an instance of this name
   auto it = AllSfcCoupling.find(Name);

   // if found, return the pointer
   if (it != AllSfcCoupling.end()) {
      return it->second.get();

      // otherwise print error message and return nullptr
   } else {
      LOG_ERROR("SfcCoupling::get: Attempted to retrieve non-existent "
                "surface coupling object:");
      LOG_ERROR("{} has not been defined or has been removed", Name);
      return nullptr;
   }
}

// Detaches CouplingAlarm from the clock; avoiding dangling pointer
SfcCoupling::~SfcCoupling() { StepperClock->detachAlarm(&CouplingAlarm); }

// Remove surface coupling object by name
void SfcCoupling::erase(const std::string Name) { AllSfcCoupling.erase(Name); }

// Remove all surface coupling objects
void SfcCoupling::clear() {
   AllSfcCoupling.clear();
   DefaultSfcCoupling = nullptr; // prevent dangling pointer
}

// Return the number of completed coupling intervals
I8 SfcCoupling::getNIntervals() const { return NIntervals; }

// Getter for private member CouplingAlarm
Alarm *SfcCoupling::getCouplingAlarm() { return &CouplingAlarm; }

// Create views of the raw coupling data arrays
void SfcCoupling::attachData(const Real *CplToOcnData, Real *OcnToCplData) {

   Kokkos::LayoutStride CplToOcnLayout, OcnToCplLayout;

   if (Layout == CouplingLayout::MCT) {
      // MCT layout: (NCellsOwned, NCouplerImports) - field idx strides faster
      CplToOcnLayout = Kokkos::LayoutStride(NCouplerImports, 1, NCellsOwned,
                                            NCouplerImports);
      OcnToCplLayout = Kokkos::LayoutStride(NCouplerExports, 1, NCellsOwned,
                                            NCouplerExports);
   } else if (Layout == CouplingLayout::MOAB) {
      // MOAB layout: (NCouplerImports, NCellsOwned) - cell idx strides faster
      CplToOcnLayout =
          Kokkos::LayoutStride(NCouplerImports, NCellsOwned, NCellsOwned, 1);
      OcnToCplLayout =
          Kokkos::LayoutStride(NCouplerExports, NCellsOwned, NCellsOwned, 1);
   } else {
      ABORT_ERROR("SfcCoupling::attachData: Unknown coupling layout");
   }

   // Pointers passed to wrap coupler's host buffer (no allocation)
   CplToOcnHost = decltype(CplToOcnHost)(CplToOcnData, CplToOcnLayout);
   OcnToCplHost = decltype(OcnToCplHost)(OcnToCplData, OcnToCplLayout);

   // Labels passed so device copies are allocated
   CplToOcnDevice = decltype(CplToOcnDevice)("CplToOcnDevice", CplToOcnLayout);
   OcnToCplDevice = decltype(OcnToCplDevice)("OcnToCplDevice", OcnToCplLayout);

   // Defensive so that slots Omega doesn't pack stay zero
   deepCopy(OcnToCplDevice, 0.0_Real);
}

void SfcCoupling::importFromCoupler(Forcing *ForcingState, VertCoord *VCoord) {

   if (CplToOcnHost.data() == nullptr) {
      ABORT_ERROR(
          "CplToOcnHost is not attached to data. The SfcCoupling::attachData "
          "method must be called before importing data from the coupler.");
   }

   // Local copy so the lambda does not capture this
   const auto Idx = ImportIdx;

   auto &StressForcing = ForcingState->SfcStressForcing;
   auto &TracerForcing = ForcingState->TracerForcing;

   OMEGA_SCOPE(LocCplToOcn, CplToOcnDevice);
   OMEGA_SCOPE(LocZonalStress, StressForcing.ZonalStressCell);
   OMEGA_SCOPE(LocMeridStress, StressForcing.MeridStressCell);
   OMEGA_SCOPE(LocSnowFlux, TracerForcing.SnowFluxCell);
   OMEGA_SCOPE(LocRainFlux, TracerForcing.RainFluxCell);
   OMEGA_SCOPE(LocEvaporationFlux, TracerForcing.EvaporationFluxCell);
   OMEGA_SCOPE(LocSeaIceFreshWaterFlux, TracerForcing.SeaIceFreshWaterFluxCell);
   OMEGA_SCOPE(LocIceRunoffFlux, TracerForcing.IceRunoffFluxCell);
   OMEGA_SCOPE(LocRiverRunoffFlux, TracerForcing.RiverRunoffFluxCell);
   OMEGA_SCOPE(LocLatentHeatFluxEvap, TracerForcing.LatentHeatFluxEvapCell);
   OMEGA_SCOPE(LocSensibleHeatFlux, TracerForcing.SensibleHeatFluxCell);
   OMEGA_SCOPE(LocLongWaveHeatFluxUp, TracerForcing.LongWaveHeatFluxUpCell);
   OMEGA_SCOPE(LocLongWaveHeatFluxDown, TracerForcing.LongWaveHeatFluxDownCell);
   OMEGA_SCOPE(LocSeaIceHeatFlux, TracerForcing.SeaIceHeatFluxCell);
   OMEGA_SCOPE(LocShortWaveHeatFlux, TracerForcing.ShortWaveHeatFluxCell);
   OMEGA_SCOPE(LocSeaIceSaltFlux, TracerForcing.SeaIceSaltFluxCell);
   OMEGA_SCOPE(LocIceFrac, ForcingState->IceFractionCell);
   OMEGA_SCOPE(LocWindSpeed10m, ForcingState->WindSpeed10mCell);
   OMEGA_SCOPE(LocSurfacePressure, VCoord->SurfacePressure);

   // copy data from the coupler's x2o buffer to the device
   deepCopy(CplToOcnDevice, CplToOcnHost);

   parallelFor(
       {NCellsOwned}, KOKKOS_LAMBDA(int ICell) {
          LocZonalStress(ICell)          = LocCplToOcn(Idx[Taux], ICell);
          LocMeridStress(ICell)          = LocCplToOcn(Idx[Tauy], ICell);
          LocSnowFlux(ICell)             = LocCplToOcn(Idx[Snow], ICell);
          LocRainFlux(ICell)             = LocCplToOcn(Idx[Rain], ICell);
          LocEvaporationFlux(ICell)      = LocCplToOcn(Idx[Evap], ICell);
          LocSeaIceFreshWaterFlux(ICell) = LocCplToOcn(Idx[Meltw], ICell);
          LocIceRunoffFlux(ICell)        = LocCplToOcn(Idx[Rofi], ICell);
          LocRiverRunoffFlux(ICell)      = LocCplToOcn(Idx[Rofl], ICell);
          LocLatentHeatFluxEvap(ICell)   = LocCplToOcn(Idx[Lat], ICell);
          LocSensibleHeatFlux(ICell)     = LocCplToOcn(Idx[Sen], ICell);
          LocLongWaveHeatFluxUp(ICell)   = LocCplToOcn(Idx[Lwup], ICell);
          LocLongWaveHeatFluxDown(ICell) = LocCplToOcn(Idx[Lwdn], ICell);
          LocSeaIceHeatFlux(ICell)       = LocCplToOcn(Idx[Melth], ICell);
          LocShortWaveHeatFlux(ICell)    = LocCplToOcn(Idx[Swnet], ICell);
          LocSeaIceSaltFlux(ICell)       = LocCplToOcn(Idx[Salt], ICell);
          LocIceFrac(ICell)              = LocCplToOcn(Idx[Ifrac], ICell);

          // Duu10n is the square of the 10 m wind speed (m^2/s^2)
          LocWindSpeed10m(ICell) = Math::sqrt(LocCplToOcn(Idx[Duu10n], ICell));
          // Limit sea ice basal pressure (Pa) to 5 m of seawater equivalent
          const Real SeaIcePressure = Math::min(LocCplToOcn(Idx[Bpress], ICell),
                                                Real(MaxSeaIcePressure));
          // Compute the relative sea level pressure (Pa)
          const Real SeaLevelPressure = LocCplToOcn(Idx[Pslv], ICell) - AtmRefP;
          // Compute the relative surface pressure (Pa)
          LocSurfacePressure(ICell) = SeaIcePressure + SeaLevelPressure;
       });

   VCoord->updateSurfacePressure(MeshHalo);
   ForcingState->computeAll(); // halo exchange + interpolate stresses to edges
}

void SfcCoupling::exportToCoupler(const VertCoord *VCoord) {

   if (OcnToCplHost.data() == nullptr) {
      ABORT_ERROR(
          "OcnToCplHost is not attached to data. The SfcCoupling::attachData "
          "method must be called before exporting data to the coupler.");
   }

   // Local copy so the lambda does not capture this
   const auto Idx = ExportIdx;

   OMEGA_SCOPE(LocOcnToCpl, OcnToCplDevice);
   OMEGA_SCOPE(LocAvgSfcTemperature, AvgSfcTemperature);
   OMEGA_SCOPE(LocAvgSfcSalinity, AvgSfcSalinity);
   OMEGA_SCOPE(LocAvgExtraEnergy, AvgExtraEnergy);
   OMEGA_SCOPE(LocMeltPotentialFlux, MeltPotentialFlux);
   OMEGA_SCOPE(LocAvgFrazilMassFlux, AvgFrazilMassFlux);
   OMEGA_SCOPE(LocAvgFrazilSaltFlux, AvgFrazilSaltFlux);
   OMEGA_SCOPE(LocAvgFrazilEnergyFlux, AvgFrazilEnergyFlux);
   OMEGA_SCOPE(LocAvgSfcNormVel, AvgSfcNormalVelocity);
   OMEGA_SCOPE(LocAvgSfcSshGrad, AvgSfcSshGrad);
   OMEGA_SCOPE(LocInstSshCell, VCoord->SshCell);
   OMEGA_SCOPE(LocReconZonal, ReconZonalScratch);
   OMEGA_SCOPE(LocReconMerid, ReconMeridScratch);

   // A local Teos10Eos is constructed here rather than reusing Eos's
   // instance: calcPtFromCt() needs no config-derived state (fixed
   // polynomial coefficients only), so this avoids exposing Eos internals.
   Eos *DefEos       = Eos::getInstance();
   EosType EosChoice = DefEos->EosChoice;
   Teos10Eos LocTeos10(VCoord);
   bool IsTeos10 = (EosChoice == EosType::Teos10Eos);
   OMEGA_SCOPE(LocSalinityConv, DefEos->SalinityConv);

   VectorReconOnCell ReconCell(Mesh);

   // TEOS-10 conversion is applied once per coupling interval to the averaged
   // conservative temperature and absolute salinity. Therefore this computes
   // PtFromCt(mean(Sa), mean(Ct)), not mean(PtFromCt(Sa, Ct)); these are not
   // generally equivalent because the conversion is nonlinear. A true time
   // average of the converted quantity would require converting each timestep
   // before accumulating it. The absolute-to-practical salinity conversion is
   // affine in each cell, so converting the mean is exact for salinity.
   parallelFor(
       {NCellsOwned}, KOKKOS_LAMBDA(int ICell) {
          const Real Ct = LocAvgSfcTemperature(ICell);
          const Real Sa = LocAvgSfcSalinity(ICell);
          const Real Pt = IsTeos10 ? LocTeos10.calcPtFromCt(Sa, Ct) : Ct;

          LocOcnToCpl(Idx[T], ICell) =
              Pt + TkFrz; // C to K temperature conversion
          // The Baltic Sea offset is negative, so very fresh water there
          // would convert to negative Practical Salinity, which sea ice
          // cannot handle
          LocOcnToCpl(Idx[S], ICell) =
              Math::max(LocSalinityConv.calcSpFromSa(ICell, Sa), 0.0_Real);

          ReconCell(LocReconZonal, LocReconMerid, ICell, LocAvgSfcNormVel);
          LocOcnToCpl(Idx[U], ICell) = LocReconZonal(ICell);
          LocOcnToCpl(Idx[V], ICell) = LocReconMerid(ICell);

          ReconCell(LocReconZonal, LocReconMerid, ICell, LocAvgSfcSshGrad);
          LocOcnToCpl(Idx[Dhdx], ICell) = LocReconZonal(ICell);
          LocOcnToCpl(Idx[Dhdy], ICell) = LocReconMerid(ICell);

          LocOcnToCpl(Idx[Ssh], ICell)     = LocInstSshCell(ICell);
          LocOcnToCpl(Idx[H2otemp], ICell) = LocAvgExtraEnergy(ICell);
          LocOcnToCpl(Idx[Q], ICell)       = LocMeltPotentialFlux(ICell);
          LocOcnToCpl(Idx[Frazilm], ICell) = LocAvgFrazilMassFlux(ICell);
          LocOcnToCpl(Idx[Frazils], ICell) = LocAvgFrazilSaltFlux(ICell);
          LocOcnToCpl(Idx[Frazilh], ICell) = LocAvgFrazilEnergyFlux(ICell);
       });

   deepCopy(OcnToCplHost, OcnToCplDevice);

   resetAccumulators();
   NIntervals++; // Increment the completed coupling interval counter
}

void SfcCoupling::updateExportFields(const OceanState *State,
                                     const Array3DReal &TracerArray,
                                     const Forcing *ForcingState,
                                     const Frazil *FrazilPtr,
                                     const VertCoord *VCoord) {

   I4 TemperatureIdx, SalinityIdx;
   Tracers::getIndex(TemperatureIdx, "Temperature");
   Tracers::getIndex(SalinityIdx, "Salinity");
   auto Temperature =
       Kokkos::subview(TracerArray, TemperatureIdx, Kokkos::ALL, Kokkos::ALL);
   auto Salinity =
       Kokkos::subview(TracerArray, SalinityIdx, Kokkos::ALL, Kokkos::ALL);

   // current time level is index 0
   auto NormalVel   = State->getNormalVelocity(0);
   auto PseudoThick = State->getPseudoThickness(0);

   const bool HasFrazil    = (FrazilPtr != nullptr);
   const auto &ExtraEnergy = ForcingState->TracerForcing.ExtraEnergyCell;
   auto FrazilMassFlux = HasFrazil ? FrazilPtr->FrazilMassFlux : Array1DReal();
   auto FrazilSaltFlux = HasFrazil ? FrazilPtr->FrazilSaltFlux : Array1DReal();
   auto FrazilEnergyFlux =
       HasFrazil ? FrazilPtr->FrazilEnergyFlux : Array1DReal();
   const EosType EosChoice = Eos::getInstance()->EosChoice;

   // Local copies so the lambdas do not capture this
   const I4 LocNAccumSteps        = NAccumSteps;
   const R8 LocCplTimeStepSeconds = CouplingTimeStepSeconds;

   OMEGA_SCOPE(LocMinLayerCell, VCoord->MinLayerCell);
   OMEGA_SCOPE(LocSurfacePressure, VCoord->SurfacePressure);
   OMEGA_SCOPE(LocAvgSfcSalinity, AvgSfcSalinity);
   OMEGA_SCOPE(LocAvgSfcTemp, AvgSfcTemperature);
   OMEGA_SCOPE(LocAvgExtraEnergy, AvgExtraEnergy);
   OMEGA_SCOPE(LocAvgFrazilMassFlux, AvgFrazilMassFlux);
   OMEGA_SCOPE(LocAvgFrazilSaltFlux, AvgFrazilSaltFlux);
   OMEGA_SCOPE(LocAvgFrazilEnergyFlux, AvgFrazilEnergyFlux);
   OMEGA_SCOPE(LocMeltPotentialFlux, MeltPotentialFlux);

   parallelFor(
       {NCellsOwned}, KOKKOS_LAMBDA(int ICell) {
          const int KSfc = LocMinLayerCell(ICell);

          // 1. SST (CT ~ [C]) and SSS (SA [g/kg]) running averages
          const Real NewAvgSfcTemp = updateAverage(
              LocAvgSfcTemp(ICell), Temperature(ICell, KSfc), LocNAccumSteps);
          LocAvgSfcTemp(ICell) = NewAvgSfcTemp;

          const Real NewAvgSfcSal = updateAverage(
              LocAvgSfcSalinity(ICell), Salinity(ICell, KSfc), LocNAccumSteps);
          LocAvgSfcSalinity(ICell) = NewAvgSfcSal;

          LocAvgExtraEnergy(ICell) = updateAverage(
              LocAvgExtraEnergy(ICell), ExtraEnergy(ICell), LocNAccumSteps);

          // 2. Frazil fluxes and melt potential
          if (HasFrazil) {
             // Invert FrazilMassFlux and FrazilSaltFlux to match the existing
             // MPAS-O / E3SM export convention (positive out of the ocean).
             // This is an exception to the standard coupler convention (see
             // E3SM-Project/E3SM#8928). FrazilEnergyFlux is exported without
             // inversion because frazil ice has negative enthalpy, so frazil
             // formation adds heat energy to the ocean (positive into ocean).
             // TODO: Drop mass/salt negation after E3SM#8928 is merged
             const Real NewAvgFrazilMassFlux =
                 updateAverage(LocAvgFrazilMassFlux(ICell),
                               -FrazilMassFlux(ICell), LocNAccumSteps);
             LocAvgFrazilMassFlux(ICell) = NewAvgFrazilMassFlux;
             LocAvgFrazilSaltFlux(ICell) =
                 updateAverage(LocAvgFrazilSaltFlux(ICell),
                               -FrazilSaltFlux(ICell), LocNAccumSteps);
             LocAvgFrazilEnergyFlux(ICell) =
                 updateAverage(LocAvgFrazilEnergyFlux(ICell),
                               FrazilEnergyFlux(ICell), LocNAccumSteps);

             // Cells with frazil formation can not drive sea ice melting
             if (NewAvgFrazilMassFlux > Real(0.0)) {
                LocMeltPotentialFlux(ICell) = Real(0.0);
             } else {
                const Real CtFreezing = Eos::calcCtFreezing(
                    EosChoice, NewAvgSfcSal, LocSurfacePressure(ICell), 0.0);
                const Real MeltEnergy = RhoSw * Cp0Sw *
                                        PseudoThick(ICell, KSfc) *
                                        (CtFreezing - NewAvgSfcTemp);
                LocMeltPotentialFlux(ICell) =
                    Math::min(Real(0.0), MeltEnergy) / LocCplTimeStepSeconds;
             }
          }
       });

   OMEGA_SCOPE(LocCellsOnEdge, Mesh->CellsOnEdge);
   OMEGA_SCOPE(LocDcEdge, Mesh->DcEdge);
   OMEGA_SCOPE(LocSshCell, VCoord->SshCell);
   OMEGA_SCOPE(LocMinLayerEdgeBot, VCoord->MinLayerEdgeBot);
   OMEGA_SCOPE(LocMaxLayerEdgeTop, VCoord->MaxLayerEdgeTop);
   OMEGA_SCOPE(LocAvgSfcSshGrad, AvgSfcSshGrad);
   OMEGA_SCOPE(LocAvgSfcNormalVel, AvgSfcNormalVelocity);

   parallelFor(
       {NEdgesAll}, KOKKOS_LAMBDA(int IEdge) {
          const int KMin = LocMinLayerEdgeBot(IEdge);
          const int KMax = LocMaxLayerEdgeTop(IEdge);

          // exclude outer halo edges whose layer range is invalid
          if (KMin <= KMax) {
             LocAvgSfcNormalVel(IEdge) =
                 updateAverage(LocAvgSfcNormalVel(IEdge),
                               NormalVel(IEdge, KMin), LocNAccumSteps);

             const int ICell0 = LocCellsOnEdge(IEdge, 0);
             const int ICell1 = LocCellsOnEdge(IEdge, 1);

             const Real SshCell0 = pressureAdjustedSsh(
                 LocSshCell(ICell0), LocSurfacePressure(ICell0));
             const Real SshCell1 = pressureAdjustedSsh(
                 LocSshCell(ICell1), LocSurfacePressure(ICell1));

             const Real SshGrad = (SshCell1 - SshCell0) / LocDcEdge(IEdge);

             LocAvgSfcSshGrad(IEdge) = updateAverage(LocAvgSfcSshGrad(IEdge),
                                                     SshGrad, LocNAccumSteps);
          }
       });

   NAccumSteps++;
}

void SfcCoupling::resetAccumulators() {
   // Reset fields to 0 for the next coupling interval
   deepCopy(AvgSfcTemperature, 0.0_Real);
   deepCopy(AvgSfcSalinity, 0.0_Real);
   deepCopy(MeltPotentialFlux, 0.0_Real);
   deepCopy(AvgFrazilMassFlux, 0.0_Real);
   deepCopy(AvgFrazilSaltFlux, 0.0_Real);
   deepCopy(AvgFrazilEnergyFlux, 0.0_Real);
   deepCopy(AvgSfcNormalVelocity, 0.0_Real);
   deepCopy(AvgSfcSshGrad, 0.0_Real);
   deepCopy(AvgExtraEnergy, 0.0_Real);

   NAccumSteps = 0; // Reset step counter for the next coupling interval
}
} // namespace OMEGA
