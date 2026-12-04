#ifndef OMEGA_SURFACECOUPLING_H
#define OMEGA_SURFACECOUPLING_H
//===-- ocn/SfcCouling.h - surface coupling ----------------*- C++ -*-===//
//
/// \file
/// \brief Contains the coupling variables exchanged with the coupler
///
/// The SfcCouling class contains the variables exchanged with the coupler
/// for a sub-domain of the global horizontal mesh.
//
//===----------------------------------------------------------------------===//

#include "DataTypes.h"
#include "Forcing.h"
#include "Frazil.h"
#include "GlobalConstants.h"
#include "HorzMesh.h"
#include "OceanState.h"
#include "TimeMgr.h"
#include "TimeStepper.h"

#include <array>
#include <string>

namespace OMEGA {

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

/// Sea ice basal pressure is limited to 5 m of seawater equivalent
/// TODO: This should be a config option, but for now it is hard-coded.
constexpr Real MaxSeaIcePressure = RhoSw * Gravity * 5.0_Real;

enum class CouplingLayout { MCT, MOAB };

// Parameters needed to initialize a SfcCoupling object. The information
// needed to initialize these parameters is provided by the coupler.
struct CouplingInitParams {
   int NCouplerImports;
   int NCouplerExports;
   std::map<std::string, int> ImportIdxMap;
   std::map<std::string, int> ExportIdxMap;
   TimeInterval CouplingTimeStep;
   CouplingLayout Layout;
};

// o2x: Ocean to Coupler
class OcnToCplFields {
 public:
   ///< So_t    [K], in-situ approx (potential temp at P=0)
   HostArray1DReal AvgSfcTemperatureH;

   ///< So_s    [psu], paractical salinity
   HostArray1DReal AvgSfcSalinityH;

   ///< So_u    [m s^-1]
   HostArray1DReal AvgSfcVelocityZonalH;

   ///< So_v    [m s^-1]
   HostArray1DReal AvgSfcVelocityMeridH;

   ///< So_dhdx [m m-1], zonal sea surface slope
   HostArray1DReal AvgSfcSshGradZonalH;
   ///< So_dhdy [m m-1], meridional sea surface slope
   HostArray1DReal AvgSfcSshGradMeridH;

   ///< So_ssh [m]
   /// instantaneous field, so no device mirror is needed
   HostArray1DReal InstSshCellH;

   ///< Faoo_h2otemp [W m^-2], extra heat in ocn due to water mass fluxes
   HostArray1DReal AvgExtraEnergyH;
   ///< Fioo_q [W m^-2], ocean melt and freeze potential
   HostArray1DReal MeltPotentialFluxH;
   ///< Fioo_frazilm [kg m^-2 s^-1], ocean frazil mass production
   HostArray1DReal AvgFrazilMassFluxH;
   ///< Fioo_frazils [kg m^-2 s^-1], ocean frazil salt production
   HostArray1DReal AvgFrazilSaltFluxH;
   ///< Fioo_frazilh [W m^-2], ocean frazil heat production
   HostArray1DReal AvgFrazilEnergyFluxH;

   // Accumulate one ocean timestep's contribution to the running averages
   void updateFields(const OceanState *State, const Array3DReal &TracerArray,
                     const Array1DReal &ExtraEnergy, const Frazil *FrazilPtr,
                     const Real CouplingTimeStepSeconds, I4 NAccumSteps,
                     I4 NCellsOwned, I4 NEdgesAll);

   // Copy device arrays into their host mirrors and do unit conversion.
   void copyToHost();

   // Reset all fields to 0
   void resetFields();

   OcnToCplFields(const std::string &Suffix, const HorzMesh *Mesh);

 private:
   // Device arrays are private to prevent any code from mirroring to host
   // except through copyToHost(), so that the different unit bewteen the
   // device and host mirrors of temperature and salinity are not exposed to
   // the rest of the code.
   Array1DReal AvgSfcTemperature;   // [C], conservative temperature
   Array1DReal AvgSfcSalinity;      // [g kg^-1], absolute salinity
   Array1DReal AvgExtraEnergy;      // [W m-2], energy for atm "energy fixer"
   Array1DReal MeltPotentialFlux;   // [W m^-2], melt and freeze potential
   Array1DReal AvgFrazilMassFlux;   // [kg m^-2 s^-1], frazil mass production
   Array1DReal AvgFrazilSaltFlux;   // [kg m^-2 s^-1], frazil salt production
   Array1DReal AvgFrazilEnergyFlux; // [W m^-2], frazil heat production

   Array1DReal AvgSfcNormalVelocity; // [m s^-1], velocity normal to edge
   Array1DReal AvgSfcSshGrad;        // [m m^-1], ssh gradient normal to edge

   // Scratch buffers for the in-situ and Kelvin temperature conversion and
   // paractical salinity conversio done in copyToHost()
   Array1DReal InSituTempScratch; // [K], in-situ approx (potential temp at P=0)
   Array1DReal PracSalinityScratch; // [Psu], Parctical salinity
   // Scratch arrays for edge normal vector field reconstructed to cell centers
   Array1DReal ReconZonalScratch;
   Array1DReal ReconMeridScratch;
};

/// A class for interfacing with the coupler

/// The SfcCoupling class provides a container for the variables exchanged
/// to (o2x) and from (x2o) the coupler.
class SfcCoupling {

 private:
   // Coupler fields Omega exchanges. Enum order must match the name lists.
   enum ImportField : int {
      Taux,   ///< Foxx_taux  [N m^-2]
      Tauy,   ///< Foxx_tauy  [N m^-2]
      Swnet,  ///< Foxx_swnet [W m^-2]
      Sen,    ///< Foxx_sen   [W m^-2]
      Lat,    ///< Foxx_lat   [W m^-2]
      Lwup,   ///< Foxx_lwup  [W m^-2]
      Lwdn,   ///< Faxa_lwdn  [W m^-2]
      Salt,   ///< Fioi_salt  [kg m^-2 s^-1]
      Melth,  ///< Fioi_melth [W m^-2]
      Meltw,  ///< Fioi_meltw [kg m^-2 s^-1]
      Snow,   ///< Faxa_snow  [kg m^-2 s^-1]
      Rain,   ///< Faxa_rain  [kg m^-2 s^-1]
      Evap,   ///< Foxx_evap  [kg m^-2 s^-1]
      Rofl,   ///< Foxx_rofl  [kg m^-2 s^-1]
      Rofi,   ///< Foxx_rofi  [kg m^-2 s^-1]
      Bpress, ///< Si_bpress  [Pa]
      Pslv,   ///< Sa_pslv    [Pa]
      NImport ///< count, keep last
   };
   static constexpr std::array<const char *, NImport> ImportNames = {
       "Foxx_taux", "Foxx_tauy", "Foxx_swnet", "Foxx_sen",   "Foxx_lat",
       "Foxx_lwup", "Faxa_lwdn", "Fioi_salt",  "Fioi_melth", "Fioi_meltw",
       "Faxa_snow", "Faxa_rain", "Foxx_evap",  "Foxx_rofl",  "Foxx_rofi",
       "Si_bpress", "Sa_pslv"};
   static_assert(ImportNames.size() == NImport);

   enum ExportField : int {
      T,
      S,
      U,
      V,
      Ssh,
      Dhdx,
      Dhdy,
      H2otemp,
      Q,
      Frazilm,
      Frazils,
      Frazilh,
      NExport
   };
   static constexpr std::array<const char *, NExport> ExportNames = {
       "So_t",   "So_s",         "So_u",         "So_v",
       "So_ssh", "So_dhdx",      "So_dhdy",      "Faoo_h2otemp",
       "Fioo_q", "Fioo_frazilm", "Fioo_frazils", "Fioo_frazilh"};
   static_assert(ExportNames.size() == NExport);

   // Construct a new local coupling object
   SfcCoupling(const std::string &Name_, const HorzMesh *Mesh,
               const int NCouplerImport_, const int NCouplerExports_,
               const std::map<std::string, int> &ImportIdxMap,
               const std::map<std::string, int> &ExportIdxMap,
               TimeStepper *Stepper, const TimeInterval &CouplingTimeStep,
               const CouplingLayout &Layout);

   // Forbid copy and move construction
   SfcCoupling(const SfcCoupling &) = delete;
   SfcCoupling(SfcCoupling &&)      = delete;

   // Look up a coupler field index; aborts if missing or out of range
   static int findIdx(const std::map<std::string, int> &Map,
                      const std::string &Name, int NFields);

   // Number of ocn timesteps acccumulated over the coupling interval
   I4 NAccumSteps;
   // Number of completed coupling intervals
   I8 NIntervals;
   // Length of coupling timestep in second. Follows Omegas convention of
   // storing timestep length as a double (cf. Real) to maintain precision
   R8 CouplingTimeStepSeconds;

   CouplingLayout Layout; ///< Coupling layout (MCT or MOAB)

   Alarm CouplingAlarm; ///< Alarm for coupling interval

   // Coupler buffer index of each ImportField / ExportField
   Kokkos::Array<int, NImport> ImportIdx;
   Kokkos::Array<int, NExport> ExportIdx;

   // Unmanaged views of the coupler's x2o/o2x buffers: they only wrap the
   // coupler-owned pointer (no allocation or copy) and Omega never frees it.
   // Strides map the MCT (field fastest) or MOAB (cell fastest) ordering to
   // (Field, Cell) indexing.
   Kokkos::View<const Real **, Kokkos::LayoutStride, Kokkos::HostSpace,
                Kokkos::MemoryTraits<Kokkos::Unmanaged>>
       CplToOcnHost;
   Kokkos::View<Real **, Kokkos::LayoutStride, Kokkos::HostSpace,
                Kokkos::MemoryTraits<Kokkos::Unmanaged>>
       OcnToCplHost;

   /// Device copy of host views. Built with the same layout so deepCopy from
   /// the host buffer is a single contiguous memcpy rather than a strided copy.
   Kokkos::View<Real **, Kokkos::LayoutStride, MemSpace> CplToOcnDevice;

   static SfcCoupling *DefaultSfcCoupling;
   static std::map<std::string, std::unique_ptr<SfcCoupling>> AllSfcCoupling;

 public:
   std::string Name;

   I4 NCellsOwned; ///< Number of cells owned by this task
   I4 NEdgesAll;   ///< Total number (owned+halo) of local edges

   // The values below will be larger than InportIdx.size() and
   // ExportIdxMap.size() because omega does not ingest all cpl fields (e.g.
   // BGC, landice), yet...
   I4 NCouplerImports; ///< Num of fields in the x2o pointer array
   I4 NCouplerExports; ///< Num of fields in the o2x pointer array

   // Coupling Variable containers
   OcnToCplFields OcnToCpl; ///< Ocean to Coupler (o2x)

   // Methods

   /// Create a new surface coupling by calling the constructor and put it
   /// in the AllSfcCoupling map
   static SfcCoupling *create(const std::string &Name, const HorzMesh *Mesh,
                              const int NCouplerImports,
                              const int NCouplerExports,
                              const std::map<std::string, int> &ImportIdxMap,
                              const std::map<std::string, int> &ExportIdxMap,
                              TimeStepper *Stepper,
                              const TimeInterval &CouplingTimeStep,
                              const CouplingLayout &CouplingLayout);

   /// Initialize SfcCoupling
   static int init(const CouplingInitParams &CouplingInitParams);

   /// Destructor - deallocates all memory and deletes an SfcCoupling
   ~SfcCoupling();

   /// Dealllocates arrays
   static void clear();

   /// Remove surface coupling object by name
   static void erase(const std::string InName);

   /// Get the default surface coupling object
   static SfcCoupling *getDefault();

   /// Get a surface coupling object by name
   static SfcCoupling *get(const std::string name);

   // Return the number of completed coupling intervals
   I8 getNIntervals() const;

   /// Get a pointer to the coupling alarm
   Alarm *getCouplingAlarm();

   /// Create views of the coupling data arrays
   void attachData(const Real *CplToOcnData, Real *OcnToCplData);

   /// Copies the coupler's x2o buffer to device and unpacks it into the
   /// surface forcing and VCoord->SurfacePressure, including halo exchanges.
   /// Called by ocnRun at the start of every coupling interval.
   void importFromCoupler(Forcing *ForcingState, VertCoord *VCoord);

   /// Export data from OcnToCpl object into the unmanaged view of o2x pointer
   void exportToCoupler();

   /// Update the export fields
   void updateExportFields(const OceanState *State,
                           const Array3DReal &TracerArray,
                           const Frazil *FrazilPtr);
};

} // end namespace OMEGA
#endif // defined OMEGA_SURFACECOUPLING_H
