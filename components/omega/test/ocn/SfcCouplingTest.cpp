#include "SfcCoupling.h"
#include "AuxiliaryState.h"
#include "Config.h"
#include "DataTypes.h"
#include "Decomp.h"
#include "Eos.h"
#include "Field.h"
#include "Forcing.h"
#include "Frazil.h"
#include "GlobalConstants.h"
#include "Halo.h"
#include "HorzMesh.h"
#include "IO.h"
#include "IOStream.h"
#include "Logging.h"
#include "MachEnv.h"
#include "MathUtils.h"
#include "OceanTestCommon.h"
#include "OmegaKokkos.h"
#include "Pacer.h"
#include "TimeStepper.h"
#include "VertAdv.h"
#include "VertCoord.h"
#include "mpi.h"

#include <algorithm>

using namespace OMEGA;

struct TestSetup {

   std::map<std::string, int> ImportIdxMap = {
       {"Foxx_taux", 3},  {"Foxx_tauy", 8},  {"Foxx_swnet", 0},
       {"Foxx_sen", 1},   {"Foxx_lat", 2},   {"Foxx_lwup", 4},
       {"Faxa_lwdn", 5},  {"Fioi_salt", 6},  {"Fioi_melth", 7},
       {"Fioi_meltw", 9}, {"Faxa_snow", 10}, {"Faxa_rain", 11},
       {"Foxx_evap", 12}, {"Foxx_rofl", 13}, {"Foxx_rofi", 14},
       {"Si_bpress", 15}, {"Sa_pslv", 16}};
   std::map<std::string, int> ExportIdxMap = {
       {"So_t", 2},         {"So_s", 4},          {"So_u", 6},
       {"So_v", 9},         {"So_dhdx", 5},       {"So_dhdy", 3},
       {"So_ssh", 1},       {"Faoo_h2otemp", 0},  {"Fioo_q", 8},
       {"Fioo_frazilm", 7}, {"Fioo_frazils", 11}, {"Fioo_frazilh", 10}};
};

CouplingInitParams mockCouplingInitParams(
    CouplingLayout Layout                        = CouplingLayout::MCT,
    std::optional<TimeInterval> CouplingTimeStep = std::nullopt) {

   TestSetup Setup;

   auto *DefTimeStepper = TimeStepper::getDefault();
   TimeInterval CouplingTimeStep_ =
       CouplingTimeStep.value_or(DefTimeStepper->getTimeStep());

   CouplingInitParams CouplingParams{.NImportFields    = 17,
                                     .NExportFields    = 12,
                                     .ImportIdxMap     = Setup.ImportIdxMap,
                                     .ExportIdxMap     = Setup.ExportIdxMap,
                                     .CouplingTimeStep = CouplingTimeStep_,
                                     .Layout           = Layout};

   return CouplingParams;
}

std::string toString(const CouplingLayout &Layout) {
   switch (Layout) {
   case CouplingLayout::MCT:
      return "MCT";
   case CouplingLayout::MOAB:
      return "MOAB";
   default:
      return "Unknown";
   }
}

HostArray1DReal makeCellVarryingArray(const std::string &Name, const int NCells,
                                      const Real Base) {
   HostArray1DReal Array(Name, NCells);
   for (int Cell = 0; Cell < NCells; Cell++) {
      Array(Cell) = Base + Cell;
   }
   return Array;
}

// Shared index formula for packing/unpacking from raw coupler buffer
int flatIdx(const CouplingLayout Layout, const int Cell, const int Field,
            const int NCells, const int NFields) {
   if (Layout == CouplingLayout::MCT)
      return Cell * NFields + Field;
   else // MOAB
      return Field * NCells + Cell;
}

int initSfcCouplingTest(const std::string &MeshFile) {

   int Err = 0;

   MachEnv::init(MPI_COMM_WORLD);
   MachEnv *DefEnv  = MachEnv::getDefault();
   MPI_Comm DefComm = DefEnv->getComm();

   initLogging(DefEnv);
   LOG_INFO("------ Surface Coupling unit tests ------");

   // Open config file
   Config("Omega");
   Config::readAll("omega.yml");

   // Force ConstantEos so calcPtFromCt() is a no-op, letting tests below use
   // simple mocked Temperature/Salinity without the TEOS-10 polynomial
   Config *OmegaConfig = Config::getOmegaConfig();
   Config EosConfig("Eos");
   OmegaConfig->get(EosConfig);
   EosConfig.set("EosType", std::string("constant"));

   // Initialize time stepper and get model clock
   TimeStepper::init1();
   TimeStepper *DefStepper = TimeStepper::getDefault();
   Clock *ModelClock       = DefStepper->getClock();

   IO::init(DefComm);
   Decomp::init(MeshFile);

   // Initialize streams
   Field::init(ModelClock);
   IOStream::init(ModelClock);

   // Initialize the halo used by the pressure import fields.
   Halo::init();
   HorzMesh::init(ModelClock);

   VertCoord::init();

   int StateErr = OceanState::init();
   if (StateErr != 0) {
      Err++;
      LOG_ERROR("SfcCouplingTest: Error initializing defualt ocean state");
   }

   Eos::init();
   Frazil::init();

   Forcing::init();
   Tracers::init();

   // Needed by SfcCoupling::updateExportFields, which recomputes the
   // momentum/vertical aux variables so SshCell is current
   VertAdv::init();
   AuxiliaryState::init();

   return Err;
}

int testImportFromCoupler(const CouplingLayout Layout) {

   int Err = 0;

   auto CouplingParams = mockCouplingInitParams(Layout);
   Err += SfcCoupling::init(CouplingParams);

   SfcCoupling *DefCoupling = SfcCoupling::getDefault();

   int NCells   = DefCoupling->NCellsOwned;
   int NImports = DefCoupling->NImportFields;
   int NExports = DefCoupling->NExportFields;

   std::vector<Real> CplToOcnData(NCells * NImports, 0.0);
   std::vector<Real> OcnToCplData(NCells * NExports, 0.0);

   auto fillImportField = [&](const std::string &Name) {
      const int FieldIdx = CouplingParams.ImportIdxMap.at(Name);
      for (int Cell = 0; Cell < NCells; Cell++) {
         CplToOcnData[flatIdx(Layout, Cell, FieldIdx, NCells, NImports)] =
             static_cast<Real>(FieldIdx + Cell);
      }
   };

   fillImportField("Foxx_taux");
   fillImportField("Foxx_tauy");
   fillImportField("Foxx_swnet");
   fillImportField("Foxx_sen");
   fillImportField("Foxx_lat");
   fillImportField("Foxx_lwup");
   fillImportField("Faxa_lwdn");
   fillImportField("Fioi_salt");
   fillImportField("Fioi_melth");
   fillImportField("Fioi_meltw");
   fillImportField("Faxa_snow");
   fillImportField("Faxa_rain");
   fillImportField("Foxx_evap");
   fillImportField("Foxx_rofl");
   fillImportField("Foxx_rofi");
   fillImportField("Si_bpress");
   fillImportField("Sa_pslv");

   // Push one cell's sea ice pressure above the 5 m limit so the clamp in
   // importFromCoupler is exercised
   const int BPressFieldIdx = CouplingParams.ImportIdxMap.at("Si_bpress");
   CplToOcnData[flatIdx(Layout, 0, BPressFieldIdx, NCells, NImports)] =
       2.0_Real * MaxSeaIcePressure;

   DefCoupling->attachData(CplToOcnData.data(), OcnToCplData.data());
   DefCoupling->importFromCoupler();

   auto checkImportField = [&](const HostArray1DReal &Field,
                               const std::string &Name) {
      const int FieldIdx = CouplingParams.ImportIdxMap.at(Name);
      HostArray1DReal Expected =
          makeCellVarryingArray("Expected" + Name, NCells, Real(FieldIdx));
      return arraysEqual(Field, Expected);
   };

   auto checkSurfacePressure = [&]() {
      const int BPressIdx = CouplingParams.ImportIdxMap.at("Si_bpress");
      const int PslvIdx   = CouplingParams.ImportIdxMap.at("Sa_pslv");
      HostArray1DReal Expected("ExpectedSurfacePressure", NCells);
      for (int Cell = 0; Cell < NCells; Cell++) {
         const Real BPress = Math::min(
             CplToOcnData[flatIdx(Layout, Cell, BPressIdx, NCells, NImports)],
             MaxSeaIcePressure);
         Expected(Cell) = BPress + Real(PslvIdx + Cell) - AtmRefP;
      }
      return arraysEqual(DefCoupling->CplToOcn.SurfacePressureH, Expected);
   };

   auto ImportPass =
       checkImportField(DefCoupling->CplToOcn.SfcStressZonalH, "Foxx_taux") &&
       checkImportField(DefCoupling->CplToOcn.SfcStressMeridH, "Foxx_tauy") &&
       checkImportField(DefCoupling->CplToOcn.ShortWaveHeatFluxH,
                        "Foxx_swnet") &&
       checkImportField(DefCoupling->CplToOcn.SensibleHeatFluxH, "Foxx_sen") &&
       checkImportField(DefCoupling->CplToOcn.LatentHeatFluxEvapH,
                        "Foxx_lat") &&
       checkImportField(DefCoupling->CplToOcn.LongWaveHeatFluxUpH,
                        "Foxx_lwup") &&
       checkImportField(DefCoupling->CplToOcn.LongWaveHeatFluxDownH,
                        "Faxa_lwdn") &&
       checkImportField(DefCoupling->CplToOcn.SeaIceSaltFluxH, "Fioi_salt") &&
       checkImportField(DefCoupling->CplToOcn.SeaIceHeatFluxH, "Fioi_melth") &&
       checkImportField(DefCoupling->CplToOcn.SeaIceFreshWaterFluxH,
                        "Fioi_meltw") &&
       checkImportField(DefCoupling->CplToOcn.SnowFluxH, "Faxa_snow") &&
       checkImportField(DefCoupling->CplToOcn.RainFluxH, "Faxa_rain") &&
       checkImportField(DefCoupling->CplToOcn.EvaporationFluxH, "Foxx_evap") &&
       checkImportField(DefCoupling->CplToOcn.RiverRunoffFluxH, "Foxx_rofl") &&
       checkImportField(DefCoupling->CplToOcn.IceRunoffFluxH, "Foxx_rofi") &&
       checkSurfacePressure();

   if (ImportPass) {
      LOG_INFO("SfcCouplingTest: importFromCoupler with {} layout PASS",
               toString(Layout));
   } else {
      Err++;
      LOG_ERROR("SfcCouplingTest: importFromCoupler with {} layout FAIL",
                toString(Layout));
   }

   SfcCoupling::clear();

   return Err;
}

int testApplyImportFields() {

   int Err = 0;

   auto CouplingParams = mockCouplingInitParams();
   Err += SfcCoupling::init(CouplingParams);

   Forcing *DefForcing      = Forcing::getDefault();
   SfcCoupling *DefCoupling = SfcCoupling::getDefault();

   int NCells   = DefCoupling->NCellsOwned;
   int NImports = DefCoupling->NImportFields;
   int NExports = DefCoupling->NExportFields;

   std::vector<Real> CplToOcnData(NCells * NImports, 0.0);
   std::vector<Real> OcnToCplData(NCells * NExports, 0.0);

   int Offset = 27;

   auto setImportField = [&](HostArray1DReal &Field, const std::string &Name) {
      const int FieldIdx       = CouplingParams.ImportIdxMap.at(Name);
      HostArray1DReal Expected = makeCellVarryingArray(
          "Expected" + Name, NCells, Real(FieldIdx + Offset));
      deepCopy(Field, Expected);
   };

   setImportField(DefCoupling->CplToOcn.SfcStressZonalH, "Foxx_taux");
   setImportField(DefCoupling->CplToOcn.SfcStressMeridH, "Foxx_tauy");
   setImportField(DefCoupling->CplToOcn.ShortWaveHeatFluxH, "Foxx_swnet");
   setImportField(DefCoupling->CplToOcn.SensibleHeatFluxH, "Foxx_sen");
   setImportField(DefCoupling->CplToOcn.LatentHeatFluxEvapH, "Foxx_lat");
   setImportField(DefCoupling->CplToOcn.LongWaveHeatFluxUpH, "Foxx_lwup");
   setImportField(DefCoupling->CplToOcn.LongWaveHeatFluxDownH, "Faxa_lwdn");
   setImportField(DefCoupling->CplToOcn.SeaIceSaltFluxH, "Fioi_salt");
   setImportField(DefCoupling->CplToOcn.SeaIceHeatFluxH, "Fioi_melth");
   setImportField(DefCoupling->CplToOcn.SeaIceFreshWaterFluxH, "Fioi_meltw");
   setImportField(DefCoupling->CplToOcn.SnowFluxH, "Faxa_snow");
   setImportField(DefCoupling->CplToOcn.RainFluxH, "Faxa_rain");
   setImportField(DefCoupling->CplToOcn.EvaporationFluxH, "Foxx_evap");
   setImportField(DefCoupling->CplToOcn.RiverRunoffFluxH, "Foxx_rofl");
   setImportField(DefCoupling->CplToOcn.IceRunoffFluxH, "Foxx_rofi");

   HostArray1DReal ExpectedSfcPress =
       makeCellVarryingArray("ExpectedSurfacePressure", NCells, 100.0_Real);
   deepCopy(DefCoupling->CplToOcn.SurfacePressureH, ExpectedSfcPress);

   DefCoupling->applyImportFields(DefForcing, VertCoord::getDefault());

   auto checkAppliedField = [&](const Array1DReal &Field,
                                const std::string &Name) {
      const int FieldIdx       = CouplingParams.ImportIdxMap.at(Name);
      HostArray1DReal Expected = makeCellVarryingArray(
          "Expected" + Name, NCells, Real(FieldIdx + Offset));
      auto Owned = Kokkos::subview(Field, std::pair(0, NCells));
      return arraysEqual(Owned, Expected);
   };

   VertCoord *DefVertCoord = VertCoord::getDefault();
   auto OwnedSfcPress =
       Kokkos::subview(DefVertCoord->SurfacePressure, std::pair(0, NCells));
   bool SfcPressPass = arraysEqual(OwnedSfcPress, ExpectedSfcPress);

   auto ApplyPass =
       checkAppliedField(DefForcing->SfcStressForcing.ZonalStressCell,
                         "Foxx_taux") &&
       checkAppliedField(DefForcing->SfcStressForcing.MeridStressCell,
                         "Foxx_tauy") &&
       checkAppliedField(DefForcing->TracerForcing.ShortWaveHeatFluxCell,
                         "Foxx_swnet") &&
       checkAppliedField(DefForcing->TracerForcing.SensibleHeatFluxCell,
                         "Foxx_sen") &&
       checkAppliedField(DefForcing->TracerForcing.LatentHeatFluxEvapCell,
                         "Foxx_lat") &&
       checkAppliedField(DefForcing->TracerForcing.LongWaveHeatFluxUpCell,
                         "Foxx_lwup") &&
       checkAppliedField(DefForcing->TracerForcing.LongWaveHeatFluxDownCell,
                         "Faxa_lwdn") &&
       checkAppliedField(DefForcing->TracerForcing.SeaIceSaltFluxCell,
                         "Fioi_salt") &&
       checkAppliedField(DefForcing->TracerForcing.SeaIceHeatFluxCell,
                         "Fioi_melth") &&
       checkAppliedField(DefForcing->TracerForcing.SeaIceFreshWaterFluxCell,
                         "Fioi_meltw") &&
       checkAppliedField(DefForcing->TracerForcing.SnowFluxCell, "Faxa_snow") &&
       checkAppliedField(DefForcing->TracerForcing.RainFluxCell, "Faxa_rain") &&
       checkAppliedField(DefForcing->TracerForcing.EvaporationFluxCell,
                         "Foxx_evap") &&
       checkAppliedField(DefForcing->TracerForcing.RiverRunoffFluxCell,
                         "Foxx_rofl") &&
       checkAppliedField(DefForcing->TracerForcing.IceRunoffFluxCell,
                         "Foxx_rofi") &&
       SfcPressPass;

   if (ApplyPass) {
      LOG_INFO("SfcCouplingTest: applyImportFields PASS");
   } else {
      Err++;
      LOG_ERROR("SfcCouplingTest: applyImportFields FAIL");
   }

   SfcCoupling::clear();

   return Err;
}

int testUpdateExportFields(const I4 NSteps) {

   int Err = 0;

   auto *DefStepper = TimeStepper::getDefault();

   // Coupling interval spans NSteps ocean timesteps
   auto CouplingParams = mockCouplingInitParams(
       CouplingLayout::MCT, DefStepper->getTimeStep() * NSteps);

   Err += SfcCoupling::init(CouplingParams);

   SfcCoupling *DefCoupling = SfcCoupling::getDefault();
   OceanState *DefState     = OceanState::getDefault();
   VertCoord *DefVertCoord  = VertCoord::getDefault();
   Frazil *DefFrazil        = Frazil::getDefault();

   int NCells = DefCoupling->NCellsOwned;

   Real TempBase  = static_cast<Real>(CouplingParams.ExportIdxMap.at("So_t"));
   Real SalinBase = static_cast<Real>(CouplingParams.ExportIdxMap.at("So_s"));

   I4 TempIdx, SalinIdx;
   Tracers::getIndex(TempIdx, "Temperature");
   Tracers::getIndex(SalinIdx, "Salinity");

   // Run exactly NSteps updates. Clock and alarm behavior is covered by
   // TimeMgrTest; keeping this test focused on field accumulation avoids
   // advancing a shared clock with alarms from cleared test objects.
   for (I4 Step = 0; Step < NSteps; ++Step) {
      Real CurrStep = static_cast<Real>(DefCoupling->getNAccumSteps());

      HostArray2DReal TempH  = Tracers::getHostByIndex(0, TempIdx);
      HostArray2DReal SalinH = Tracers::getHostByIndex(0, SalinIdx);

      for (int Cell = 0; Cell < NCells; Cell++) {
         int KSfc = DefVertCoord->MinLayerCellH(Cell);

         TempH(Cell, KSfc)  = TempBase + Cell + CurrStep;
         SalinH(Cell, KSfc) = SalinBase + Cell + CurrStep;
      }
      Tracers::copyToDevice(0);

      DefCoupling->updateExportFields(DefState, Tracers::getAll(0), DefFrazil);
   }

   // Sanity check: the expected number of updates was performed
   if (DefCoupling->getNAccumSteps() != NSteps) {
      Err++;
      LOG_ERROR("SfcCouplingTest: updateExportFields FAIL - "
                "NAccumSteps = {}, expected {}",
                DefCoupling->getNAccumSteps(), NSteps);
   }

   // copyToHost() is the only sanctioned way to read the averages; it also
   // converts temp to in-situ Kelvin (identity CT->PT w/ ConstantEos)
   DefCoupling->OcnToCpl.copyToHost();
   auto &AvgTempH  = DefCoupling->OcnToCpl.AvgSfcTemperatureH;
   auto &AvgSalinH = DefCoupling->OcnToCpl.AvgSfcSalinityH;

   // Only accumulated round-off error (no discretization/truncation error),
   // so use a tighter tolerance than tests comparing against analytic
   // solutions of numerical operators.
   Real RTol                    = sizeof(Real) == 4 ? 1e-5 : 1e-10;
   Real StepOffset              = static_cast<Real>(NSteps - 1) / 2.0;
   HostArray1DReal ExpectedTemp = makeCellVarryingArray(
       "ExpectedTemp", NCells, TempBase + StepOffset + TkFrz);
   HostArray1DReal ExpectedSalin =
       makeCellVarryingArray("ExpectedSalin", NCells, SalinBase + StepOffset);

   // copyToHost() converts absolute to practical salinity with the per-cell
   // TEOS-10 conversion from Eos, which EosTest checks against GSW-C
   const SalinityConversion &SalinityConv = Eos::getInstance()->SalinityConv;
   HostArray1DReal SpSlopeH = createHostMirrorCopy(SalinityConv.SpFromSaSlope);
   HostArray1DReal SpOffsetH =
       createHostMirrorCopy(SalinityConv.SpFromSaOffset);

   I4 TempErr  = 0;
   I4 SalinErr = 0;

   for (int Cell = 0; Cell < NCells; Cell++) {
      if (!Math::isApprox(AvgTempH(Cell), ExpectedTemp(Cell), RTol)) {
         TempErr++;
      }

      const Real ExpectedSp = Math::max(
          SpSlopeH(Cell) * ExpectedSalin(Cell) + SpOffsetH(Cell), Real(0.0));
      if (!Math::isApprox(AvgSalinH(Cell), ExpectedSp, RTol)) {
         SalinErr++;
      }
   }

   if (TempErr == 0) {
      LOG_INFO("SfcCouplingTest: updateExportFields PASS - "
               "AvgSfcTemperature within relative tolerance of {}",
               RTol);
   } else {
      Err += TempErr;
      LOG_ERROR("SfcCouplingTest: updateExportFields FAIL - "
                "AvgSfcTemperature outside relative tolerance of {} for {} "
                "cells",
                RTol, TempErr);
   }

   if (SalinErr == 0) {
      LOG_INFO("SfcCouplingTest: updateExportFields PASS - "
               "AvgSfcSalinity within relative tolerance of {}",
               RTol);
   } else {
      Err += SalinErr;
      LOG_ERROR("SfcCouplingTest: updateExportFields FAIL - "
                "AvgSfcSalinity outside relative tolerance of {} for {} "
                "cells",
                RTol, SalinErr);
   }

   SfcCoupling::clear();
   return Err;
}

int testExportToCoupler(const CouplingLayout Layout) {

   int Err = 0;

   auto CouplingParams = mockCouplingInitParams(Layout);
   Err += SfcCoupling::init(CouplingParams);

   SfcCoupling *DefCoupling = SfcCoupling::getDefault();
   OceanState *DefState     = OceanState::getDefault();
   VertCoord *DefVertCoord  = VertCoord::getDefault();
   Frazil *DefFrazil        = Frazil::getDefault();

   int NCells   = DefCoupling->NCellsOwned;
   int NImports = DefCoupling->NImportFields;
   int NExports = DefCoupling->NExportFields;

   std::vector<Real> CplToOcnData(NCells * NImports, 0.0);
   std::vector<Real> OcnToCplData(NCells * NExports, 0.0);

   int TempIdx  = CouplingParams.ExportIdxMap.at("So_t");
   int SalinIdx = CouplingParams.ExportIdxMap.at("So_s");
   int SshIdx   = CouplingParams.ExportIdxMap.at("So_ssh");

   DefCoupling->attachData(CplToOcnData.data(), OcnToCplData.data());

   HostArray1DReal ExpectedTemp =
       makeCellVarryingArray("ExpectedTemp", NCells, Real(TempIdx));
   HostArray1DReal ExpectedSalin =
       makeCellVarryingArray("ExpectedSalin", NCells, Real(SalinIdx));
   HostArray1DReal ExpectedSsh =
       makeCellVarryingArray("ExpectedSsh", NCells, Real(SshIdx));

   // Expected practical salinity from the per-cell TEOS-10 conversion. The
   // device may fuse the multiply-add, so compare within roundoff rather than
   // exactly.
   const SalinityConversion &SalinityConv = Eos::getInstance()->SalinityConv;
   HostArray1DReal SpSlopeH = createHostMirrorCopy(SalinityConv.SpFromSaSlope);
   HostArray1DReal SpOffsetH =
       createHostMirrorCopy(SalinityConv.SpFromSaOffset);
   const Real SpRTol = sizeof(Real) == 4 ? 1e-6 : 1e-14;

   // Seed the averages through the public API: at NAccumSteps == 0,
   // Welford's update reduces to AvgSfc* := mocked value, so one call sets
   // the averages to exactly ExpectedTemp/ExpectedSalin.
   I4 TempTracerIdx, SalinTracerIdx;
   Tracers::getIndex(TempTracerIdx, "Temperature");
   Tracers::getIndex(SalinTracerIdx, "Salinity");

   HostArray2DReal TempH  = Tracers::getHostByIndex(0, TempTracerIdx);
   HostArray2DReal SalinH = Tracers::getHostByIndex(0, SalinTracerIdx);
   for (int Cell = 0; Cell < NCells; Cell++) {
      int KSfc           = DefVertCoord->MinLayerCellH(Cell);
      TempH(Cell, KSfc)  = ExpectedTemp(Cell);
      SalinH(Cell, KSfc) = ExpectedSalin(Cell);
   }
   Tracers::copyToDevice(0);

   DefCoupling->updateExportFields(DefState, Tracers::getAll(0), DefFrazil);

   auto SshCellOwned =
       Kokkos::subview(DefVertCoord->SshCell, std::pair(0, NCells));
   deepCopy(SshCellOwned, ExpectedSsh);

   DefCoupling->exportToCoupler();

   // Check 1: exportToCoupler properly packs into OcnToCplView.
   // NormalVelocity is accumulated on edges and reconstructed at cell centers
   // during copyToHost(). Recon correctness is tested in HorzOperatorsTest.
   // copyToHost() converts conservative temperature to in-situ Kelvin and
   // absolute salinity to practical salinity.

   // TODO: Add end-to-end SSH-gradient accumulation/export coverage if we
   // decide to continue passing ssh grad (cf. ssh directly) to mpas-si
   int PackErr = 0;
   for (int Cell = 0; Cell < NCells; Cell++) {
      if (OcnToCplData[flatIdx(Layout, Cell, TempIdx, NCells, NExports)] !=
          ExpectedTemp(Cell) + TkFrz) {
         PackErr++;
      }
      const Real ExpectedSp = Math::max(
          SpSlopeH(Cell) * ExpectedSalin(Cell) + SpOffsetH(Cell), Real(0.0));
      if (!Math::isApprox(
              OcnToCplData[flatIdx(Layout, Cell, SalinIdx, NCells, NExports)],
              ExpectedSp, SpRTol)) {
         PackErr++;
      }
      if (OcnToCplData[flatIdx(Layout, Cell, SshIdx, NCells, NExports)] !=
          ExpectedSsh(Cell)) {
         PackErr++;
      }
   }

   if (PackErr == 0) {
      LOG_INFO("SfcCouplingTest: exportToCoupler with {} layout PASS",
               toString(Layout));
   } else {
      Err += PackErr;
      LOG_ERROR("SfcCouplingTest: exportToCoupler with {} layout FAIL - "
                "{} packing errors",
                toString(Layout), PackErr);
   }

   // Check 2: resetFields() zeroed the running-average accumulators
   HostArray1DReal ZeroArray("ZeroArray", NCells);
   deepCopy(ZeroArray, 0.0);

   // AvgSfcTemperatureH holds Kelvin, so a reset (0 degC) mirrors to TkFrz
   HostArray1DReal ZeroTempArray("ZeroTempArray", NCells);
   deepCopy(ZeroTempArray, TkFrz);

   // Refresh OcnToCpl's own host mirrors post-reset, rather than creating
   // separate test-only mirrors
   DefCoupling->OcnToCpl.copyToHost();

   int ResetErr = 0;
   if (!arraysEqual(DefCoupling->OcnToCpl.AvgSfcTemperatureH, ZeroTempArray))
      ResetErr++;
   // AvgSfcSalinityH holds Practical Salinity: a reset (Sa = 0) converts to the
   // offset, which is zero outside the Baltic Sea and negative inside it. This
   // check therefore also tests the clamp of exported salinity at zero, in
   // the Baltic Sea cells of the test mesh.
   if (!arraysEqual(DefCoupling->OcnToCpl.AvgSfcSalinityH, ZeroArray))
      ResetErr++;
   if (!arraysEqual(DefCoupling->OcnToCpl.AvgSfcVelocityZonalH, ZeroArray))
      ResetErr++;
   if (!arraysEqual(DefCoupling->OcnToCpl.AvgSfcVelocityMeridH, ZeroArray))
      ResetErr++;

   if (ResetErr == 0) {
      LOG_INFO("SfcCouplingTest: exportToCoupler resetFields PASS");
   } else {
      Err += ResetErr;
      LOG_ERROR("SfcCouplingTest: exportToCoupler resetFields FAIL");
   }

   // Check 3: NAccumSteps was reset to 0
   if (DefCoupling->getNAccumSteps() != 0) {
      Err++;
      LOG_ERROR("SfcCouplingTest: exportToCoupler reset counter FAIL");
   } else {
      LOG_INFO("SfcCouplingTest: exportToCoupler reset counter PASS");
   }

   SfcCoupling::clear();

   return Err;
}

int testEraseAndGet() {

   int Err = 0;

   TestSetup Setup;
   auto *DefMesh         = HorzMesh::getDefault();
   auto *DefStepper      = TimeStepper::getDefault();
   TimeInterval TimeStep = DefStepper->getTimeStep();

   // test creation of a non-default, named surface coupling object
   SfcCoupling::create("AnotherSfcCoupling", DefMesh, 15, 12,
                       Setup.ImportIdxMap, Setup.ExportIdxMap, DefStepper,
                       TimeStep, CouplingLayout::MCT);

   if (SfcCoupling::get("AnotherSfcCoupling")) {
      LOG_INFO("SfcCouplingTest: Non-default SfcCoupling retrieval PASS");
   } else {
      Err++;
      LOG_ERROR("SfcCouplingTest: Non-default SfcCoupling retrieval FAIL");
   }

   // test erase
   SfcCoupling::erase("AnotherSfcCoupling");

   // get() logs an expected error here; wrap with spdlog::set_level to
   // silence it if the message becomes confusing in test logs
   if (SfcCoupling::get("AnotherSfcCoupling")) {
      Err++;
      LOG_ERROR("SfcCouplingTest: erased SfcCoupling retrieval FAIL");
   } else {
      LOG_INFO("SfcCouplingTest: erased SfcCoupling retrieval PASS");
   }

   return Err;
}

void finalizeSfcCouplingTest() {

   AuxiliaryState::clear();
   VertAdv::clear();
   Tracers::clear();
   Eos::destroyInstance();
   Frazil::clear();
   Forcing::clear();
   OceanState::clear();
   VertCoord::clear();
   HorzMesh::clear();
   Field::clear();
   Dimension::clear();
   TimeStepper::clear();
   Halo::clear();
   Decomp::clear();
   MachEnv::removeAll();
}

int sfcCouplingTest(const std::string &MeshFile = "OmegaMesh.nc") {

   int Err = initSfcCouplingTest(MeshFile);

   if (Err != 0) {
      LOG_CRITICAL("SfcCouplingTest: Error initializing");
   }

   Err += testImportFromCoupler(CouplingLayout::MCT);
   Err += testImportFromCoupler(CouplingLayout::MOAB);

   Err += testApplyImportFields();

   Err += testUpdateExportFields(1);
   Err += testUpdateExportFields(5);

   Err += testExportToCoupler(CouplingLayout::MCT);
   Err += testExportToCoupler(CouplingLayout::MOAB);

   Err += testEraseAndGet();

   if (Err == 0) {
      LOG_INFO("SfcCouplingTest: Successful completion");
   }

   finalizeSfcCouplingTest();

   return Err;
}

int main(int argc, char *argv[]) {

   int RetVal = 0;

   MPI_Init(&argc, &argv);
   Kokkos::initialize(argc, argv);
   Pacer::initialize(MPI_COMM_WORLD);
   Pacer::setPrefix("Omega:");

   RetVal += sfcCouplingTest();

   Pacer::finalize();
   Kokkos::finalize();
   MPI_Barrier(MPI_COMM_WORLD);
   MPI_Finalize();

   if (RetVal >= 256)
      RetVal = 255;
   if (RetVal == 0)
      LOG_INFO("------ SufaceCoupling unit tests successful ------");

   return RetVal;
} // end of main
