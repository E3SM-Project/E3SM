/*
Copyright (c) 2013-2018,  Los Alamos National Security, LLC (LANS)
and the University Corporation for Atmospheric Research (UCAR).

Unless noted otherwise source code is licensed under the BSD license.
Additional copyright and license information can be found in the LICENSE file
distributed with this code, or at http://mpas-dev.github.io/license.html
*/

// ===================================================
//! Includes
// ===================================================

#include <algorithm>
#include <set>
#include <fstream>
#include <sstream>
#include <limits>
#include <cassert>
#include "Interface_velocity_solver.hpp"

// ===================================================
//! Namespaces
// ===================================================

#define changeTrianglesOwnership


// ice_problem pointer

int Ordering = 0; //ordering ==0 means that the mesh is extruded layerwise, whereas ordering==1 means that the mesh is extruded columnwise.
MPI_Comm comm, reducedComm;
bool isDomainEmpty = true;
bool first_time_step = true;
int nCells_F, nEdges_F, nVertices_F;
int nCellsSolve_F, nEdgesSolve_F, nVerticesSolve_F;
int nVertices, nEdges, nTriangles, globalVertexStride, globalEdgeStride,globalTriangleStride;
int maxNEdgesOnCell_F;
int const *cellsOnEdge_F, *cellsOnVertex_F, *verticesOnCell_F,
    *verticesOnEdge_F, *edgesOnCell_F, *indexToCellID_F, *indexToEdgeID_F, *indexToVertexID_F, *nEdgesOnCells_F,
    *verticesMask_F, *cellsMask_F, *dirichletCellsMask_F;
std::vector<double> layersRatio, levelsNormalizedThickness;
int nLayers;
double const *xCell_F, *yCell_F, *zCell_F, *xVertex_F,  *yVertex_F, *zVertex_F, *areaTriangle_F;
std::vector<double> xCellProjected, yCellProjected, zCellProjected;
const double unit_length = 1000;
// T0 and secondsInAYear are MALI's li_constants values (kelvin_to_celsius and scyr,
// from shr_const_mod), passed in by velocity_solver_set_parameters() during
// initialization, before any other use. They have no values of their own here.
double T0;             // melting temperature of ice at atmospheric pressure [K]
double secondsInAYear; // seconds in a 365-day year [s]
double minThickness = 1e-3; //[km]
double thermal_thickness_limit; //[km]
const double minBeta = 1e-5;
double rho_ice;
double rho_ocean;
// pruneStaleCell[iCell]: cell iCell is Albany-active in the mask but no longer solid in the current geometry, as found
// by the last call of velocity_solver_prune_unanchored (empty if it has not been called).  A boundary edge of the FE
// grid touching such a cell is a calving-front (ice-margin) edge; see velocity_solver_compute_2d_grid.
std::vector<char> pruneStaleCell;
//unsigned char dynamic_ice_bit_value;
//unsigned char ice_present_bit_value;
int dynamic_ice_bit_value;
int ice_present_bit_value;
// Selects the version of the margin (thickness/elevation) extension logic used in
// importFields().  Set from the namelist option config_fem_extension_method via
// velocity_solver_set_parameters(); the integer codes must match those passed from
// li_velocity_external_block_init().
const int FEM_EXT_ISMIP6_ERA = 0;  // 'ismip6-era' (pre-ismip7-era scheme)
const int FEM_EXT_ISMIP7_ERA = 1;  // 'ismip7-era'
const int FEM_EXT_FLAT_CLIFF = 2;  // 'flat-cliff'
const int FEM_EXT_ISMIP6_ERA_LANDCAP = 3;  // 'ismip6-era-landcap': ismip6-era marine, ismip7-era terrestrial
int femExtensionMethod = FEM_EXT_ISMIP6_ERA;
// 'flat-cliff' only: maximum surface slope (dimensionless) by which an extension node may lie
// below the mean surface of its dynamic neighbors (config_fem_flat_cliff_slope_limit).
double flatCliffSlopeLimit = 0.05;
// 'flat-cliff' only: also apply the 'ismip7-era' mixed grounded/floating ramp
// (config_fem_flat_cliff_mixed_ramp).
bool flatCliffMixedRamp = false;
// 'flat-cliff' only: surface heights [km] over which a grounded extension column is blended
// from the flat-cliff column toward a floating ramp (config_fem_flat_cliff_freeboard_ramp_start
// and _end); the blend is off when the end height is not positive.
double flatCliffFreeboardRampStart = 0.0;
double flatCliffFreeboardRampEnd = 0.0;
// Largest surface slope from a dynamic neighbor down to a land extension node (any method;
// config_fem_land_downhill_slope_max); 0 turns the limit off.
double landDownhillSlopeMax = 0.0;

// Velocity condition at FE nodes on steep land walls (config_fem_land_wall_velocity), and the
// bed slope above which a land extension node is a wall (config_fem_land_wall_slope).  The
// codes must match those passed from li_velocity_external_block_init().
const int LAND_WALL_FREE = 0;
const int LAND_WALL_ZERO = 1;
int landWallVelocity = LAND_WALL_FREE;
double landWallSlope = 0.1;
// isPinnedWallCell[iCell]: MPAS cell iCell is a land wall given a zero-velocity Dirichlet
// condition.  Set each time the FE mesh is built.
std::vector<bool> isPinnedWallCell;

// global variables used for handling logging
char albany_log_filename[128];
int original_stdout; // the location of stdout before we captured it
int original_stderr; // the location of stderr before we captured it
int Interface_stdout; // the location of stdout as we use it here

//void *phgGrid = 0;
std::vector<int> indexToTriangleID,
    verticesOnTria, trianglesOnEdge, verticesOnEdge,
    trianglesProcIds, reduced_ranks;
std::vector<int> indexToVertexID, vertexToFCell, vertexProcIDs, triangleToFVertex, indexToEdgeID, edgeToFEdge,
    fVertexToTriangleID, fCellToVertex, iceMarginEdgesLIds, dirichletNodesIDs;
std::vector<double> dissipationHeatOnPrisms, velocityOnVertices, velocityOnCells,
    elevationData, thicknessData, betaData, bedTopographyData, stiffnessFactorData, effecPressData, muFrictionData, bedRoughnessData, bulkFrictionData, basalDebrisData, temperatureDataOnPrisms, smbData, thicknessOnCells, bodyForceOnBasalCell;
std::vector<bool> isVertexBoundary, isBoundaryEdge;

// only needed for creating ASCII mesh
std::vector<double> thicknessUncertaintyData;
std::vector<double> smbUncertaintyData;
std::vector<double> bmbData, bmbUncertaintyData;
std::vector<double> observedVeloXData, observedVeloYData, observedVeloUncertaintyData;
std::vector<double> observedDHDtData, observedDHDtUncertaintyData;
std::vector<double> surfaceAirTemperatureData, basalHeatFluxData;
std::vector<int> indexToCellIDData;

int numBoundaryEdges;
double radius;

exchangeList_Type const *sendCellsList_F = 0, *recvCellsList_F = 0;
exchangeList_Type const *sendEdgesList_F = 0, *recvEdgesList_F = 0;
exchangeList_Type const *sendVerticesList_F = 0, *recvVerticesList_F = 0;
exchangeList_Type sendVerticesListReversed, recvVerticesListReversed,
    sendCellsListReversed, recvCellsListReversed;

exchange::exchange(int _procID, int const* vec_first, int const* vec_last,
    int fieldDim) :
    procID(_procID), vec(vec_first, vec_last), buffer(
        fieldDim * (vec_last - vec_first)), doubleBuffer(
        fieldDim * (vec_last - vec_first)) {
}


// Is FE vertex `index` a pinned land wall?  False before the wall set has been computed.
static bool isPinnedWallVertex(int index) {
  if (isPinnedWallCell.empty())
    return false;
  return isPinnedWallCell[vertexToFCell[index]];
}


// Mark the land FE extension cells that sit on a steep wall (fjord wall, nunatak) and so get a
// zero-velocity Dirichlet condition when config_fem_land_wall_velocity='zero'.  A wall cell is
// non-dynamic, has no dirichletVelocityMask condition, has bed at or above sea level (0, as in
// importFields), touches dynamic ice, and its bed rises by a slope greater than landWallSlope
// from at least one edge-neighbor that is either dynamic or marine (bed below sea level).  Only the bed and the dynamic mask are used (not the evolving ice surface),
// so the classification cannot flicker; it is redone whenever the FE mesh is rebuilt, which
// happens whenever the dynamic cell mask changes.  All inputs are valid in the halo, so no
// communication is needed.  velocity_solver_compute_2d_grid sets isPinnedWallCell with it;
// velocity_solver_prune_unanchored calls it with the same masks and bed to count walls as fixed.
static void findLandWallCells(int const* cellsMask, int const* dirichletCellsMask,
    double const* bedTopography_F, std::vector<bool>& wallCell, bool logCount) {
  wallCell.assign(nCells_F, false);
  if (landWallVelocity == LAND_WALL_FREE)
    return;
  int numWallCells = 0;
  for (int iCell = 0; iCell < nCells_F; iCell++) {
    if ((cellsMask[iCell] & dynamic_ice_bit_value) || (dirichletCellsMask[(nLayers+1)*iCell] != 0) ||
        (bedTopography_F[iCell] < 0.0))
      continue;
    // The bed rise is measured from two kinds of neighbor:
    //  - dynamic neighbors (any bed), the glacier the wall bounds, e.g. a land-terminating
    //    valley glacier; and
    //  - marine neighbors (bed below sea level), dynamic or not: the fjord floor.
    // Without the second kind, a node next to the fjord floor is judged only against its dynamic
    // neighbors, which can be thin ice perched partway up the same wall; the wall then looks
    // gentle and the node stays free (at Helheim such a 10 m node on a +401 m bed beside a
    // -183 m fjord cell ran at the speed cap).  With it, the classification of such a node does
    // not depend on which of its neighbors happen to be dynamic.  Only cells touching dynamic
    // ice (i.e. FE nodes) are flagged.
    bool hasDynamicNeighbor = false, isWall = false;
    int nEdg = nEdgesOnCells_F[iCell];
    for (int j = 0; j < nEdg; j++) {
      int fEdge = edgesOnCell_F[maxNEdgesOnCell_F * iCell + j] - 1;
      if ((fEdge < 0) || (fEdge >= nEdges_F))
        continue;
      int c0 = cellsOnEdge_F[2 * fEdge] - 1;
      int c1 = cellsOnEdge_F[2 * fEdge + 1] - 1;
      if ((c0 < 0) || (c1 < 0) || (c0 >= nCells_F) || (c1 >= nCells_F))
        continue;
      int c = (c0 == iCell) ? c1 : c0;
      const bool dynamicNeighbor = (cellsMask[c] & dynamic_ice_bit_value);
      hasDynamicNeighbor = hasDynamicNeighbor || dynamicNeighbor;
      if (!dynamicNeighbor && (bedTopography_F[c] >= 0.0))
        continue;
      double dx = xCell_F[iCell] - xCell_F[c];
      double dy = yCell_F[iCell] - yCell_F[c];
      double dz = zCell_F[iCell] - zCell_F[c];
      double dc = std::sqrt(dx * dx + dy * dy + dz * dz);
      if ((dc > 0.0) && ((bedTopography_F[iCell] - bedTopography_F[c]) / dc > landWallSlope))
        isWall = true;
    }
    if (isWall && hasDynamicNeighbor) {
      wallCell[iCell] = true;
      numWallCells++;
    }
  }
  if (logCount)
    std::cout << "Land wall cells with zero-velocity condition (this rank, incl. halo): "
              << numWallCells << std::endl;
}

extern "C" {

// ===================================================
//! Interface functions
// ===================================================

int velocity_solver_init_mpi(int* fComm) {
  // get MPI_Comm from Fortran
  comm = MPI_Comm_f2c(*fComm);
  reducedComm = MPI_COMM_NULL;  // initialize to null so we can check if set
  return velocity_solver_init_mpi__(comm);
}


void velocity_solver_set_parameters(double const* gravity_F, double const* ice_density_F, double const* ocean_density_F,
                         double const* sea_level_F, double const* flowParamA_F,
                         double const* flowLawExponent_F, double const* dynamic_thickness_F,
                         double const* clausius_clapeyron_coeff,
                         double const* thermal_thickness_limit_F,
                         int const* li_mask_ValueDynamicIce, int const* li_mask_ValueIce,
                         int const* use_GLP_F, int const* fem_extension_method_code_F,
                         double const* flat_cliff_slope_limit_F,
                         int const* land_wall_velocity_code_F, double const* land_wall_slope_F,
                         int const* flat_cliff_mixed_ramp_F,
                         double const* flat_cliff_freeboard_ramp_start_F, double const* flat_cliff_freeboard_ramp_end_F,
                         double const* land_downhill_slope_max_F,
                         double const* melting_temperature_F, double const* seconds_per_year_F,
                         double const* gas_constant_F) {
  // This function sets parameter values used by MPAS on the C/C++ side
  T0 = *melting_temperature_F;
  secondsInAYear = *seconds_per_year_F; // must be set before scaling flowParamA below
  rho_ice = *ice_density_F;
  rho_ocean = *ocean_density_F;
  thermal_thickness_limit = *thermal_thickness_limit_F / unit_length; // Import with Albany scaling
  dynamic_ice_bit_value = *li_mask_ValueDynamicIce;
  ice_present_bit_value = *li_mask_ValueIce;
  femExtensionMethod = *fem_extension_method_code_F;
  flatCliffSlopeLimit = *flat_cliff_slope_limit_F;
  landWallVelocity = *land_wall_velocity_code_F;
  landWallSlope = *land_wall_slope_F;
  flatCliffMixedRamp = (*flat_cliff_mixed_ramp_F != 0);
  flatCliffFreeboardRampStart = *flat_cliff_freeboard_ramp_start_F / unit_length;
  flatCliffFreeboardRampEnd = *flat_cliff_freeboard_ramp_end_F / unit_length;
  landDownhillSlopeMax = *land_downhill_slope_max_F;
#ifdef MPAS_LI_ALBANY_ADDITIONAL_PHYS_PARAMS
  // Requires Albany with sandialabs/Albany#1241, which also takes the melting
  // temperature, seconds per year and gas constant.
  velocity_solver_set_physical_parameters__(*gravity_F, rho_ice, *ocean_density_F, *sea_level_F/unit_length, *flowParamA_F*std::pow(unit_length,4)*secondsInAYear,
                                            *flowLawExponent_F, *dynamic_thickness_F/unit_length, (*use_GLP_F != 0), *clausius_clapeyron_coeff,
                                            T0, secondsInAYear, *gas_constant_F);
#else
  // Older Albany keeps its own defaults (273.15 K, 3.1536e7 s, 8.314 J mol^-1 K^-1),
  // so its gas constant can differ slightly from MALI's.
  (void) gas_constant_F;
  velocity_solver_set_physical_parameters__(*gravity_F, rho_ice, *ocean_density_F, *sea_level_F/unit_length, *flowParamA_F*std::pow(unit_length,4)*secondsInAYear, 
                                            *flowLawExponent_F, *dynamic_thickness_F/unit_length, (*use_GLP_F != 0), *clausius_clapeyron_coeff);
#endif
}



void velocity_solver_export_2d_data(double const* lowerSurface_F,
    double const* thickness_F, double const* beta_F) {
  if (isDomainEmpty)
    return;
}

void velocity_solver_set_grid_data(int const* _nCells_F, int const* _nEdges_F,
    int const* _nVertices_F, int const* _nLevels, int const* _nCellsSolve_F,
    int const* _nEdgesSolve_F, int const* _nVerticesSolve_F,
    int const* _maxNEdgesOnCell_F, double const* radius_F,
    int const* _cellsOnEdge_F, int const* _cellsOnVertex_F,
    int const* _verticesOnCell_F, int const* _verticesOnEdge_F,
    int const* _edgesOnCell_F, int const* _nEdgesOnCells_F,
    int const* _indexToCellID_F,
    int const* _indexToEdgeID_F,
    int const* _indexToVertexID_F,
    double const* _xCell_F, double const* _yCell_F, double const* _zCell_F,
    double const* _xVertex_F, double const* _yVertex_F, double const* _zVertex_F,
    double const* _areaTriangle_F,
    int const* sendCellsArray_F, int const* recvCellsArray_F,
    int const* sendEdgesArray_F, int const* recvEdgesArray_F,
    int const* sendVerticesArray_F, int const* recvVerticesArray_F) {

  nCells_F = *_nCells_F;
  nEdges_F = *_nEdges_F;
  nVertices_F = *_nVertices_F;
  nLayers = *_nLevels-1;
  nCellsSolve_F = *_nCellsSolve_F;
  nEdgesSolve_F = *_nEdgesSolve_F;
  nVerticesSolve_F = *_nVerticesSolve_F;
  maxNEdgesOnCell_F = *_maxNEdgesOnCell_F;
  radius = *radius_F;
  cellsOnEdge_F = _cellsOnEdge_F;
  cellsOnVertex_F = _cellsOnVertex_F;
  verticesOnCell_F = _verticesOnCell_F;
  verticesOnEdge_F = _verticesOnEdge_F;
  edgesOnCell_F = _edgesOnCell_F;
  nEdgesOnCells_F = _nEdgesOnCells_F;
  indexToEdgeID_F = _indexToEdgeID_F;
  indexToCellID_F = _indexToCellID_F;
  indexToVertexID_F = _indexToVertexID_F;
  xCell_F = _xCell_F;
  yCell_F = _yCell_F;
  zCell_F = _zCell_F;
  xVertex_F = _xVertex_F;
  yVertex_F = _yVertex_F;
  zVertex_F = _zVertex_F;
  areaTriangle_F = _areaTriangle_F;

  thicknessOnCells.resize(nCellsSolve_F);

  sendCellsList_F = new exchangeList_Type(unpackMpiArray(sendCellsArray_F));
  recvCellsList_F = new exchangeList_Type(unpackMpiArray(recvCellsArray_F));
  sendEdgesList_F = new exchangeList_Type(unpackMpiArray(sendEdgesArray_F));
  recvEdgesList_F = new exchangeList_Type(unpackMpiArray(recvEdgesArray_F));
  sendVerticesList_F = new exchangeList_Type(
      unpackMpiArray(sendVerticesArray_F));
  recvVerticesList_F = new exchangeList_Type(
      unpackMpiArray(recvVerticesArray_F));

  if (radius > 10) {
    xCellProjected.resize(nCells_F);
    yCellProjected.resize(nCells_F);
    zCellProjected.assign(nCells_F, 0.);
    for (int i = 0; i < nCells_F; i++) {
      double r = std::sqrt(
          xCell_F[i] * xCell_F[i] + yCell_F[i] * yCell_F[i]
              + zCell_F[i] * zCell_F[i]);
      xCellProjected[i] = radius * std::asin(xCell_F[i] / r);
      yCellProjected[i] = radius * std::asin(yCell_F[i] / r);
    }
    xCell_F = &xCellProjected[0];
    yCell_F = &yCellProjected[0];
    zCell_F = &zCellProjected[0];
  }
}

void velocity_solver_init_l1l2(double const* levelsRatio_F) {
}




void velocity_solver_solve_l1l2(double const* lowerSurface_F,
    double const* thickness_F, double const* beta_F, double const* temperature_F,
    double* const dirichletVelocityXValue, double* const dirichletVelocitYValue,
    double* u_normal_F, double* xVelocityOnCell, double* yVelocityOnCell) {
}

void velocity_solver_export_l1l2_velocity() {}

void velocity_solver_init_fo(double const *levelsRatio_F) {

  velocityOnVertices.resize(2 * nVertices * (nLayers + 1), 0.);
  velocityOnCells.resize(2 * nCells_F * (nLayers + 1), 0.);

  if (isDomainEmpty)
    return;

  layersRatio.resize(nLayers);
  // !!Indexing of layers is reversed
  for (int i = 0; i < nLayers; i++)
    layersRatio[i] = levelsRatio_F[nLayers - 1 - i];

  mapCellsToVertices(velocityOnCells, velocityOnVertices, 2, nLayers, Ordering);
}

void velocity_solver_solve_fo(double const* bedTopography_F, double const* lowerSurface_F,
    double const* thickness_F, double * beta_F,
    double const* smb_F, double const* temperature_F, double const* stiffnessFactor_F,
    double* effecPress_F, double const* muFriction_F,
    double const* bedRoughnessRC_F, double const* bulkFriction_F, double const* basalDebris_F,
    double* const dirichletVelocityXValue, double* const dirichletVelocitYValue,
    double* u_normal_F, double* bodyForce_F, double* dissipation_heat_F,
    double* xVelocityOnCell, double* yVelocityOnCell, double const* deltat,
    int *error) {

  std::fill(u_normal_F, u_normal_F + nEdges_F * (nLayers+1), 0.);
  //import velocity from initial guess and from dirichlet values.
  int sizeVelOnCell = nCells_F * (nLayers + 1);
  for(int iCell=0; iCell<nCells_F; ++iCell) {
    for(int il=0; il<nLayers + 1; ++il) {
      int ilReversed = nLayers - il;
      int indexReversed = iCell * (nLayers+1) + ilReversed;
      int index = iCell * (nLayers + 1) +il;
      if(dirichletCellsMask_F[indexReversed]!=0) {
        velocityOnCells[index] = dirichletVelocityXValue[indexReversed];
        velocityOnCells[index+sizeVelOnCell] = dirichletVelocitYValue[indexReversed];
      }
      else if (!isPinnedWallCell.empty() && isPinnedWallCell[iCell]) {
        // zero-velocity Dirichlet condition at land walls (see config_fem_land_wall_velocity)
        velocityOnCells[index] = 0.0;
        velocityOnCells[index+sizeVelOnCell] = 0.0;
      }
      else {
        velocityOnCells[index] = xVelocityOnCell[indexReversed];
        velocityOnCells[index+sizeVelOnCell] = yVelocityOnCell[indexReversed];
      }
    }
  }
  mapCellsToVertices(velocityOnCells, velocityOnVertices, 2, nLayers, Ordering);

  if (!isDomainEmpty) {

    std::vector<std::pair<int, int> > marineBdyExtensionMap;
    importFields(marineBdyExtensionMap, bedTopography_F, lowerSurface_F, thickness_F, beta_F, stiffnessFactor_F, effecPress_F, muFriction_F, bedRoughnessRC_F, bulkFriction_F, basalDebris_F, temperature_F, smb_F,  minThickness);

    std::vector<double> regulThk(thicknessData);
    for (int index = 0; index < nVertices; index++)
      regulThk[index] = std::max(1e-4, thicknessData[index]);

    dissipationHeatOnPrisms.resize(nLayers * indexToTriangleID.size());
    bodyForceOnBasalCell.resize(indexToTriangleID.size());

    std::cout << "\n\nTimeStep: "<< *deltat << "\n\n"<< std::endl;

    double dt = (*deltat)/secondsInAYear;
    int albany_error;
    velocity_solver_solve_fo__(nLayers, globalVertexStride, globalTriangleStride,
        Ordering, first_time_step, indexToVertexID, indexToTriangleID, minBeta,
        regulThk, levelsNormalizedThickness, elevationData, thicknessData,
        betaData, bedTopographyData, smbData,
        stiffnessFactorData, effecPressData, muFrictionData, bedRoughnessData, bulkFrictionData, basalDebrisData,
        temperatureDataOnPrisms, bodyForceOnBasalCell, dissipationHeatOnPrisms, velocityOnVertices,
        albany_error, dt);
    *error=albany_error;
  }

  exportDissipationHeat(dissipation_heat_F);

  if (bodyForce_F!=nullptr) {
    exportBodyForce(bodyForce_F);
  }
  exportBeta(beta_F);

  exportEffectivePressure(effecPress_F);

  mapVerticesToCells(velocityOnVertices, &velocityOnCells[0], 2, nLayers,
      Ordering);

  //computing x, yVelocityOnCell
  for(int iCell=0; iCell<nCells_F; ++iCell)
    for(int il=0; il<nLayers + 1; ++il) {
      int ilReversed = nLayers - il;
      int indexReversed = iCell * (nLayers+1) + ilReversed;
      int index = iCell * (nLayers + 1) +il;
    xVelocityOnCell[indexReversed] = velocityOnCells[index];
    yVelocityOnCell[indexReversed] = velocityOnCells[index+sizeVelOnCell];
  }
    get_prism_velocity_on_FEdges(u_normal_F, velocityOnCells, edgeToFEdge);
    allToAll(u_normal_F, sendEdgesList_F, recvEdgesList_F, nLayers+1);
  std::vector<double> velOnEdges(nEdges * (nLayers+1));
  for (int i = 0; i < nEdges; i++) {
    for (int il = 0; il < nLayers+1; il++) {
      velOnEdges[i * (nLayers+1) + il] = u_normal_F[edgeToFEdge[i] * (nLayers+1) + il];
    }
  }
  first_time_step = false;
}


void velocity_solver_export_fo_velocity() {

  if (isDomainEmpty)
    return;

  velocity_solver_export_fo_velocity__(reducedComm);
}

void velocity_solver_finalize() {
  velocity_solver_finalize__();
  delete sendCellsList_F;
  delete recvCellsList_F;
  delete sendEdgesList_F;
  delete recvEdgesList_F;
  delete sendVerticesList_F;
  delete recvVerticesList_F;
}

/*duality:
 *
 *   mpas(F) |  Albany LandIce (C++)
 *  ---------|---------
 *   cell    |  vertex
 *   vertex  |  triangle
 *   edge    |  edge
 *
 */

// Find the FE triangles (dynamic MPAS vertices) that are not anchored, and return a copy of the vertex mask with the
// dynamic bit cleared on them, so that the FE grid is built without them (config_fem_prune_unanchored_ice).
//
// Floating ice that is not held by grounded ice or a Dirichlet condition has no resistance to rigid-body motion (only
// the ocean pressure acts on it), so the FE problem is singular and the velocity solve fails, typically with the
// Newton update blowing up on its first step.  The MPAS masks and cleanup (iceberg removal etc.) normally prevent this,
// but not always: e.g. a single floating dynamic cell left surrounded by non-dynamic ice, or, in the intermediate RK
// stages, a floating region that is now joined to the rest only through cells the stage geometry has thinned to
// (almost) nothing, while the masks are held at their start-of-step values.
//
// A triangle is anchored if at least two of its nodes are fixed, i.e. solid grounded ice, a Dirichlet node or a pinned
// land wall (config_fem_land_wall_velocity = 'zero'), so that one of its edges is held.  One fixed node is not enough:
// a floating patch joined to grounded ice at a single node (a "hinge"), or held by a single Dirichlet column, can
// still rotate about it with no strain and no velocity at that
// node.  (With interpolated basal friction, one grounded node holds the patch only very weakly rather than not at all,
// which still makes the solve badly conditioned; requiring two is a deliberately conservative choice.)  Anchoring then
// spreads through edges shared by two dynamic triangles, but only edges with at least one solid node and no "stale"
// node: a dynamic (Albany-active) cell that is no longer solid, e.g. a cell the RK stage geometry has (nearly) melted
// out while the masks are held at their start-of-step values, so that a path through such a neck does not count.  A
// non-dynamic node (a margin extension node, whose FE thickness comes from the extension) is allowed, so a
// one-cell-wide tongue edge-connected to grounded ice through its extension nodes stays anchored, while an isolated
// cell that touches the rest only through shared extension nodes (i.e. at single nodes) does not.  "Solid" uses the
// current geometry, not the masks: thickness greater than the dynamic thickness; "grounded" is the flotation test on
// the current thickness and bed.  Finally, a triangle all of whose nodes belong to a reached triangle is kept too (a
// backstop for margin triangles).  Triangles still not reached are not anchored.  This is evaluated before the FE grid
// is built, so the caller can rebuild the grid whenever the result changes; cells left with no FE triangle get zero
// velocity (see mapVerticesToCells).
void velocity_solver_prune_unanchored(int const* verticesMask_in_F, int const* cellsMask_in_F,
    int const* dirichletCellsMask_in_F, double const* thickness_F, double const* bedTopography_F,
    double const* dynamicThickness_F, double const* seaLevel_F, int* prunedVerticesMask_F,
    int* numPrunedGlobal_F, double* xPruned_F, double* yPruned_F, int* wallsChanged_F) {
  const double dynamicThickness = *dynamicThickness_F;
  const double seaLevel = *seaLevel_F;

  // solid ice and solid grounded ice on cells, from the current geometry (halo cells included)
  std::vector<char> solid(nCells_F, 0), solidGrounded(nCells_F, 0), stale(nCells_F, 0);
  for (int iCell = 0; iCell < nCells_F; iCell++) {
    const double H = thickness_F[iCell];
    solid[iCell] = (cellsMask_in_F[iCell] & ice_present_bit_value) && (H > dynamicThickness);
    // dynamic in the mask but no longer solid in the current geometry
    stale[iCell] = (cellsMask_in_F[iCell] & dynamic_ice_bit_value) && !solid[iCell];
    // grounded exactly as in li_calculate_mask, where ice at flotation counts as floating
    solidGrounded[iCell] = solid[iCell] && ((rho_ice / rho_ocean * H) > (seaLevel - bedTopography_F[iCell]));
  }
  pruneStaleCell.assign(stale.begin(), stale.end());

  // Pinned land walls (config_fem_land_wall_velocity = 'zero') are zero-velocity Dirichlet nodes at every level, so they
  // are fixed like dirichletVelocityMask nodes.  They are set when the grid is built (velocity_solver_compute_2d_grid);
  // this uses the same classification with the same masks and bed, so it gives the same set if the grid is built now.
  // The classification also depends on the bed, which can evolve (e.g. GIA) while the masks do not, so the set can
  // differ from the one the current grid was built with.  *wallsChanged_F reports that (on this rank), so that the
  // caller rebuilds the grid: otherwise ice kept here because of a new wall would be solved without that wall's
  // constraint.  Before the first grid build there is nothing to compare with (the grid is built then anyway).
  std::vector<bool> pinnedWall;
  findLandWallCells(cellsMask_in_F, dirichletCellsMask_in_F, bedTopography_F, pinnedWall, false);
  *wallsChanged_F = (!isPinnedWallCell.empty() && (pinnedWall != isPinnedWallCell)) ? 1 : 0;

  // seed: anchored triangles.  Only owned triangles are seeded; halo triangles get their owners' values in the exchange
  // below, so the result does not depend on the partition.  All three cells of an owned triangle are local (at least
  // one is owned and the others are its edge neighbors, in the first halo layer), and an Albany-active triangle has
  // all three cells (li_calculate_mask sets that bit only on valid vertices), so the missing-cell check below is only
  // a guard.
  std::vector<int> reached(nVertices_F, 0);
  for (int i = 0; i < nVerticesSolve_F; i++) {
    if (!(verticesMask_in_F[i] & dynamic_ice_bit_value))
      continue;
    bool anchored = false;
    int numFixed = 0;  // nodes that are solid grounded ice, Dirichlet or pinned land walls
    for (int k = 0; k < 3; k++) {
      int iCell = cellsOnVertex_F[3 * i + k] - 1;
      if ((iCell < 0) || (iCell >= nCells_F)) {
        anchored = true;  // guard only: not reached for Albany-active triangles (see above)
        break;
      }
      // velocity_solver_compute_2d_grid sets a Dirichlet node at every level where the mask is set
      bool isDirichlet = false;
      for (int il = 0; il < nLayers + 1; il++)
        isDirichlet = isDirichlet || (dirichletCellsMask_in_F[(nLayers + 1) * iCell + il] != 0);
      if (isDirichlet || solidGrounded[iCell] || pinnedWall[iCell])
        numFixed++;
    }
    reached[i] = (anchored || (numFixed >= 2)) ? 1 : 0;
  }
  allToAll(reached, sendVerticesList_F, recvVerticesList_F);

  // Spread anchoring through edges (with a solid node and no stale node) shared by two dynamic triangles.  The local
  // triangle adjacency through such edges is built once; each round exhausts local reachability with a work queue
  // (also passing through halo triangles, which only shortens the paths), then refreshes the halo from the owners.  The
  // number of rounds is set by how many partition boundaries the paths cross, not by their length.  A triangle found
  // reachable through local edges is reachable globally, so marking it is always right; the halo exchange may reset a
  // halo triangle until its owner reaches it too.  The rounds stop when no proc reaches a new owned triangle.
  std::vector<int> adjOffset(nVertices_F + 1, 0), adjList;
  {
    std::vector<std::pair<int, int> > links;
    links.reserve(nEdges_F);
    for (int iEdge = 0; iEdge < nEdges_F; iEdge++) {
      int v1 = verticesOnEdge_F[2 * iEdge] - 1;
      int v2 = verticesOnEdge_F[2 * iEdge + 1] - 1;
      int c1 = cellsOnEdge_F[2 * iEdge] - 1;
      int c2 = cellsOnEdge_F[2 * iEdge + 1] - 1;
      if ((v1 < 0) || (v2 < 0) || (v1 >= nVertices_F) || (v2 >= nVertices_F))
        continue;
      if ((c1 < 0) || (c2 < 0) || (c1 >= nCells_F) || (c2 >= nCells_F))
        continue;
      if (!(verticesMask_in_F[v1] & dynamic_ice_bit_value) || !(verticesMask_in_F[v2] & dynamic_ice_bit_value))
        continue;
      if (!(solid[c1] || solid[c2]) || stale[c1] || stale[c2])
        continue;
      links.push_back(std::make_pair(v1, v2));
      adjOffset[v1 + 1]++;
      adjOffset[v2 + 1]++;
    }
    for (int i = 0; i < nVertices_F; i++)
      adjOffset[i + 1] += adjOffset[i];
    adjList.resize(adjOffset[nVertices_F]);
    std::vector<int> fill(adjOffset.begin(), adjOffset.end() - 1);
    for (size_t l = 0; l < links.size(); l++) {
      adjList[fill[links[l].first]++] = links[l].second;
      adjList[fill[links[l].second]++] = links[l].first;
    }
  }
  std::vector<int> queue;
  queue.reserve(nVertices_F);
  while (true) {
    int changed = 0;
    queue.clear();
    for (int i = 0; i < nVertices_F; i++)
      if (reached[i])
        queue.push_back(i);
    for (size_t q = 0; q < queue.size(); q++) {
      int v = queue[q];
      for (int a = adjOffset[v]; a < adjOffset[v + 1]; a++) {
        int w = adjList[a];
        if (!reached[w]) {
          reached[w] = 1;
          queue.push_back(w);
          if (w < nVerticesSolve_F)
            changed = 1;
        }
      }
    }
    allToAll(reached, sendVerticesList_F, recvVerticesList_F);
    int globalChanged;
    MPI_Allreduce(&changed, &globalChanged, 1, MPI_INT, MPI_MAX, comm);
    if (!globalChanged)
      break;
  }

  // Closure: also keep any triangle all of whose nodes already belong to a reached triangle.  The edge rule above
  // normally reaches the outermost triangles at margins (e.g. G1-E0-E1 between G0-G1-E0 and G1-G2-E1, through the
  // edges G1-E0 and G1-E1), but not, e.g., one next to a stale node; this keeps any such triangle among nodes that are
  // already retained, as part of the normal FE boundary where the extension geometry and the calving-front condition
  // apply.  It adds no new node to the retained mesh, so it cannot bring back detached ice, a hinge, or a region beyond
  // a thin neck, and one pass is enough.
  std::vector<int> inMesh(nCells_F, 0);
  for (int i = 0; i < nVertices_F; i++) {
    if (!reached[i] || !(verticesMask_in_F[i] & dynamic_ice_bit_value))
      continue;
    for (int k = 0; k < 3; k++) {
      int iCell = cellsOnVertex_F[3 * i + k] - 1;
      if ((iCell >= 0) && (iCell < nCells_F))
        inMesh[iCell] = 1;
    }
  }
  // owned cells see all their triangles locally; refresh the halo cells from their owners
  allToAll(inMesh, sendCellsList_F, recvCellsList_F);
  for (int i = 0; i < nVerticesSolve_F; i++) {
    if (reached[i] || !(verticesMask_in_F[i] & dynamic_ice_bit_value))
      continue;
    bool allNodesInMesh = true;
    for (int k = 0; k < 3; k++) {
      int iCell = cellsOnVertex_F[3 * i + k] - 1;
      if ((iCell < 0) || (iCell >= nCells_F) || !inMesh[iCell]) {
        allNodesInMesh = false;
        break;
      }
    }
    if (allNodesInMesh)
      reached[i] = 1;
  }
  allToAll(reached, sendVerticesList_F, recvVerticesList_F);

  // pruned mask, count, and the location of the pruned triangle with the lowest global ID (for the log)
  int numPruned = 0;
  struct { int id; int rank; } localMin, globalMin;
  int me;
  MPI_Comm_rank(comm, &me);
  localMin.id = std::numeric_limits<int>::max();
  localMin.rank = me;
  int minIndex = -1;
  for (int i = 0; i < nVertices_F; i++) {
    prunedVerticesMask_F[i] = verticesMask_in_F[i];
    if ((verticesMask_in_F[i] & dynamic_ice_bit_value) && !reached[i]) {
      prunedVerticesMask_F[i] &= ~dynamic_ice_bit_value;
      if (i < nVerticesSolve_F) {
        numPruned++;
        if (indexToVertexID_F[i] < localMin.id) {
          localMin.id = indexToVertexID_F[i];
          minIndex = i;
        }
      }
    }
  }
  MPI_Allreduce(&numPruned, numPrunedGlobal_F, 1, MPI_INT, MPI_SUM, comm);
  *xPruned_F = 0.0;
  *yPruned_F = 0.0;
  if (*numPrunedGlobal_F > 0) {
    MPI_Allreduce(&localMin, &globalMin, 1, MPI_2INT, MPI_MINLOC, comm);
    double xy[2] = {0.0, 0.0};
    if ((globalMin.rank == me) && (minIndex >= 0)) {
      // the triangle itself: the MPAS vertex
      xy[0] = xVertex_F[minIndex];
      xy[1] = yVertex_F[minIndex];
    }
    MPI_Bcast(xy, 2, MPI_DOUBLE, globalMin.rank, comm);
    *xPruned_F = xy[0];
    *yPruned_F = xy[1];
  }
}

void velocity_solver_compute_2d_grid(int const* _verticesMask_F, int const* _cellsMask_F, int const* _dirichletCellsMask_F,
    double const* bedTopography_F) {
  int numProcs, me;
  verticesMask_F = _verticesMask_F;
  cellsMask_F = _cellsMask_F;
  verticesMask_F = _verticesMask_F;
  dirichletCellsMask_F = _dirichletCellsMask_F;

  findLandWallCells(cellsMask_F, dirichletCellsMask_F, bedTopography_F, isPinnedWallCell, true);

  MPI_Comm_size(comm, &numProcs);
  MPI_Comm_rank(comm, &me);
  std::vector<int> partialOffset(numProcs + 1), globalOffsetTriangles(
      numProcs + 1), globalOffsetVertices(numProcs + 1), globalOffsetEdge(
      numProcs + 1);


  // First, we compute the FE triangles belonging to this processor.
  // If changeTrianglesOwnership is not define, the triangles belonging to this
  // processor will be the subset of the triangles (MPAS vertices) owned by this proc
  // that contain dynamic ice.
  // If changeTrianglesOwnership is define, we rearrange the ownership of the triangles
  // to improve the quality of the FE mesh and avoid corner cases (see below).

  triangleToFVertex.clear();
  triangleToFVertex.reserve(nVertices_F);
  std::vector<int> fVertexToTriangle(nVertices_F, NotAnId);

  //vector containing proc ranks for owned and shared FE triangles
  trianglesProcIds.assign(nVertices_F,NotAnId);

  //vector containing proc ranks for owned and shared MPAS cells
  std::vector<int> fCellsProcIds(nCells_F);
  getProcIds(fCellsProcIds, recvCellsList_F);
#ifdef changeTrianglesOwnership
  std::vector<int> fVerticesProcIds(nVertices_F);
  getProcIds(fVerticesProcIds, recvVerticesList_F);
  for (int i(0); i < nVertices_F; i++) {
    int cellWithMinID=nCellsSolve_F;
    if ((verticesMask_F[i] & dynamic_ice_bit_value)) {
      int minCellId = std::numeric_limits<int>::max();
      int minCellIdProc(0);

      int cellProc[3];
      bool invalidCell=false;
      for (int j = 0; j < 3; j++) {
        int iCell = cellsOnVertex_F[3 * i + j] - 1;
        if(iCell >= nCells_F) {
          invalidCell = true;
          break;
        }
        int cellID = indexToCellID_F[iCell];
        cellProc[j] = fCellsProcIds[iCell];
        if(cellID < minCellId) {
          minCellId = cellID;
          cellWithMinID = iCell;
          minCellIdProc = cellProc[j];
        }
      }

      if(invalidCell) continue;

      // the proc that owns at least 2 nodes of the triangle i. If all nodes belong to different procs, procOwns2Nodes is set to -1
      int procOwns2Nodes = ((cellProc[0] ==  cellProc[1]) || (cellProc[0] ==  cellProc[2])) ? cellProc[0] :
                           (cellProc[1] == cellProc[2]) ? cellProc[1] : -1;

      int vertexProc = fVerticesProcIds[i];
      bool triangleOwnsANode = (cellProc[0] == vertexProc) || (cellProc[1] == vertexProc) || (cellProc[2] == vertexProc);

      //A triangle will be owned by a proc if:
      // 1. the proc owns at least 2 nodes of the triangle associated to that vertex, OR
      // 2. all the nodes of the triangle belong to three different procs, and the proc owns the fortran vertex  and a node OR
      // 3. the three nodes of the triangle and the fortran vertex belong to four different procs, and the proc owns the node with the minimum ID

      trianglesProcIds[i] = (procOwns2Nodes != -1) ? procOwns2Nodes :
                       triangleOwnsANode ? vertexProc :
                       minCellIdProc;

      if (trianglesProcIds[i] == me) {
        fVertexToTriangle[i] = triangleToFVertex.size();
        triangleToFVertex.push_back(i);
      } 
    }
  }
#else
  //in this case we just set the proc ranks for owned and shared FE triangles to the be the same as MPAS owned and shared vertices
  getProcIds(trianglesProcIds, recvVerticesList_F);
  for (int i(0); i < nVerticesSolve_F; i++) {
    if (verticesMask_F[i] & dynamic_ice_bit_value) {
      fVertexToTriangle[i] = triangleToFVertex.size();
      triangleToFVertex.push_back(i);
    }
  }
#endif

  nTriangles = triangleToFVertex.size();

  //Initialize the ice sheet problem with the number of FE triangles on this prov
  initialize_iceProblem(nTriangles);

  //Create a list of global IDs for FE triangles, using MPAS vertices IDs
  fVertexToTriangleID.assign(nVertices_F, NotAnId);
  for (int index(0); index < nTriangles; index++) {
    fVertexToTriangleID[triangleToFVertex[index]] = indexToVertexID_F[triangleToFVertex[index]];
  }

#ifdef changeTrianglesOwnership
  // because we change the ownership of some triangles, we need to first communicate back to the processors that used to own those triangles
  // the data of the newly owned triangles. We do this by defining "reversed" send and receive lists, communicate back using those lists, and
  // then communicate "forward" using the usual send and receive lists.
  // We could join these two step in one communication, but for the moment we do that separately
  createReverseExchangeLists(sendVerticesListReversed, recvVerticesListReversed, trianglesProcIds, indexToVertexID_F, recvVerticesList_F);
  allToAll(fVertexToTriangleID, &sendVerticesListReversed, &recvVerticesListReversed);
  allToAll(fVertexToTriangle, &sendVerticesListReversed, &recvVerticesListReversed);
  allToAll(trianglesProcIds, sendVerticesList_F, recvVerticesList_F);
#endif
  allToAll(fVertexToTriangleID, sendVerticesList_F, recvVerticesList_F);
  allToAll(fVertexToTriangle, sendVerticesList_F, recvVerticesList_F);

  //we define the vector of global triangles Ids and compute the stride between the largest and the smallest Id globally
  //This will be needed by the velocity solver to create the 3D FE mesh.
  indexToTriangleID.resize(nTriangles);
  int maxTriangleID=std::numeric_limits<int>::min(), maxGlobalTriangleID;
  for (int index(0); index < nTriangles; index++) {
    indexToTriangleID[index] = fVertexToTriangleID[triangleToFVertex[index]];
    maxTriangleID = (indexToTriangleID[index] > maxTriangleID) ? indexToTriangleID[index] : maxTriangleID;
  }

  MPI_Allreduce(&maxTriangleID, &maxGlobalTriangleID, 1, MPI_INT, MPI_MAX, comm);
  globalTriangleStride = maxGlobalTriangleID;

  // Second, we compute the FE edges belonging to the FE triangles owned by this processor.
  // We first compute boundary edges, and then all the other edges.
  std::vector<int> fEdgeToEdge(nEdges_F);

  std::vector<int> fEdgeToEdgeID(nEdges_F, NotAnId);
  edgeToFEdge.clear();
  isBoundaryEdge.clear();
  trianglesOnEdge.clear();

  edgeToFEdge.reserve(nEdges_F);
  trianglesOnEdge.reserve(nEdges_F * 2);
  isBoundaryEdge.reserve(nEdges_F);

  //we compute boundary edges (boundary edges must be the first edges)
  for (int i = 0; i < nEdges_F; i++) {
    ID fVertex1(verticesOnEdge_F[2 * i] - 1), fVertex2(
        verticesOnEdge_F[2 * i + 1] - 1);

    // skip the (shared) edge when the associated MPAS vertices are not  valid
    if((fVertex1>=nVertices_F) || (fVertex2>=nVertices_F))
      continue;

    ID triaId_1 = fVertexToTriangleID[fVertex1];
    ID triaId_2 = fVertexToTriangleID[fVertex2];
    bool isboundary = (triaId_1 == NotAnId) || (triaId_2 == NotAnId);

    ID iTria1 = fVertexToTriangle[fVertex1];
    ID iTria2 = fVertexToTriangle[fVertex2];
    if (trianglesProcIds[fVertex1] != me) {
      std::swap(fVertex1, fVertex2);
      std::swap(iTria1, iTria2);
    }
    bool belongsToLocalTriangle = (trianglesProcIds[fVertex1] == me);

    if (belongsToLocalTriangle) {
      if (isboundary) {
        fEdgeToEdge[i] = edgeToFEdge.size();
        edgeToFEdge.push_back(i);
        trianglesOnEdge.push_back(iTria1);
        trianglesOnEdge.push_back(iTria2);
        isBoundaryEdge.push_back(true);
      }
    }
  }

  numBoundaryEdges = edgeToFEdge.size();

  //then, we compute the other edges
  for (int i = 0; i < nEdges_F; i++) {

    ID fVertex1(verticesOnEdge_F[2 * i] - 1), fVertex2(
        verticesOnEdge_F[2 * i + 1] - 1);

    // skip the (shared) edge when the associated MPAS vertices are not  valid
    if((fVertex1>=nVertices_F) || (fVertex2>=nVertices_F))
      continue;

    ID iTria1 = fVertexToTriangle[fVertex1];
    ID iTria2 = fVertexToTriangle[fVertex2];

    ID triaId_1 = fVertexToTriangleID[fVertex1]; //global Triangle
    ID triaId_2 = fVertexToTriangleID[fVertex2]; //global Triangle

    if (trianglesProcIds[fVertex1] != me) {
      std::swap(fVertex1, fVertex2);
      std::swap(iTria1, iTria2);
    }

    bool belongsToAnyTriangle = (triaId_1 != NotAnId) || (triaId_2 != NotAnId);
    bool isboundary = (triaId_1 == NotAnId) || (triaId_2 == NotAnId);
    bool belongsToLocalTriangle = (trianglesProcIds[fVertex1] == me);
    bool isMine = i < nEdgesSolve_F;

    if (belongsToLocalTriangle && !isboundary) {
      fEdgeToEdge[i] = edgeToFEdge.size();
      edgeToFEdge.push_back(i);
      trianglesOnEdge.push_back(iTria1);
      trianglesOnEdge.push_back(iTria2);
      isBoundaryEdge.push_back(false);
    }
  }

  for (int fEdge = 0; fEdge < nEdges_F; fEdge++)
    fEdgeToEdgeID[fEdge] = indexToEdgeID_F[fEdge];

  nEdges = edgeToFEdge.size();
  indexToEdgeID.resize(nEdges);
  iceMarginEdgesLIds.clear();
  iceMarginEdgesLIds.reserve(numBoundaryEdges);
  int maxEdgeID=std::numeric_limits<int>::min(), maxGlobalEdgeID;
  for (int index = 0; index < nEdges; index++) {
    int fEdge = edgeToFEdge[index];
    indexToEdgeID[index] = fEdgeToEdgeID[fEdge];
    maxEdgeID = (indexToEdgeID[index] > maxEdgeID) ? indexToEdgeID[index] : maxEdgeID;

    if(index<numBoundaryEdges){
      int fCell0 = cellsOnEdge_F[2 * fEdge] - 1;
      int fCell1 = cellsOnEdge_F[2 * fEdge + 1] - 1;
      assert((fCell0<nCells_F) && (fCell1<nCells_F));
      // A cell that is still Albany-active but has (nearly) melted out (stale, see velocity_solver_prune_unanchored)
      // also puts a boundary edge on the margin: such edges appear when pruning removes the triangles beyond them,
      // e.g. in RK intermediate stages, where the masks are held at their start-of-step values.
      bool isCell0Stale = !pruneStaleCell.empty() && pruneStaleCell[fCell0];
      bool isCell1Stale = !pruneStaleCell.empty() && pruneStaleCell[fCell1];
      bool isCell0OnMargin = (!(cellsMask_F[fCell0] & dynamic_ice_bit_value) || isCell0Stale) &&
          (dirichletCellsMask_F[(nLayers+1)*fCell0] == 0) && !isPinnedWallCell[fCell0];
      bool isCell1OnMargin = (!(cellsMask_F[fCell1] & dynamic_ice_bit_value) || isCell1Stale) &&
          (dirichletCellsMask_F[(nLayers+1)*fCell1] == 0) && !isPinnedWallCell[fCell1];
      if(isCell0OnMargin || isCell1OnMargin)
        iceMarginEdgesLIds.push_back(index);
    }
  }

  MPI_Allreduce(&maxEdgeID, &maxGlobalEdgeID, 1, MPI_INT, MPI_MAX, comm);
  globalEdgeStride = maxGlobalEdgeID;

  // Third, we compute the FE vertices belonging to the FE triangles owned by this processor.
  // We need to make sure that an FE vertex is owned by a proc that owns a FE triangle that contain that vertex
  // Otherwise we might end up with weird situation where a vertex could belong to a process with no associated triangle.

  vertexToFCell.clear();
  vertexToFCell.reserve(nCells_F);

  fCellToVertex.assign(nCells_F, NotAnId);

  vertexProcIDs.clear();

  std::vector<int> verticesProcIds(nCells_F, NotAnId);

  vertexProcIDs.reserve(nCells_F);
  for (int i = 0; i < nCells_F; i++) {
    bool isMine = i < nCellsSolve_F;
    bool belongsToLocalTriangle = false;
    bool belongsToAnyTriangle = false;
    int nEdg = nEdgesOnCells_F[i];
    bool invalidVertex = false;
    int minTriangleProcId = std::numeric_limits<int>::max();
    bool nodeOwnedByATriaProc = false;
    for (int j = 0; j < nEdg; j++) {
      ID fVertex(verticesOnCell_F[maxNEdgesOnCell_F * i + j] - 1);
      if(fVertex >= nVertices_F) {
        invalidVertex = true;
        break;
      }

      ID triaId = fVertexToTriangleID[fVertex];
      belongsToLocalTriangle = belongsToLocalTriangle || (trianglesProcIds[fVertex] == me);
      belongsToAnyTriangle = belongsToAnyTriangle || (triaId != NotAnId);

      if(triaId != NotAnId) {
        nodeOwnedByATriaProc = nodeOwnedByATriaProc || (trianglesProcIds[fVertex] == fCellsProcIds[i]);
        minTriangleProcId = (trianglesProcIds[fVertex] < minTriangleProcId) ? trianglesProcIds[fVertex] : minTriangleProcId;
      }
    }

    if(invalidVertex) continue;

    if(belongsToAnyTriangle)
      verticesProcIds[i] = nodeOwnedByATriaProc ? fCellsProcIds[i] : minTriangleProcId;

    if (belongsToLocalTriangle) {
      fCellToVertex[i] = vertexToFCell.size();
      vertexToFCell.push_back(i);
      vertexProcIDs.push_back(reduced_ranks[verticesProcIds[i]]);
    }
  }
  nVertices = vertexToFCell.size();

  int maxVertexID=std::numeric_limits<int>::min(), maxGlobalVertexID;
  indexToVertexID.resize(nVertices);
  for (int index = 0; index < nVertices; index++) {
    int fCell = vertexToFCell[index];
    indexToVertexID[index] = indexToCellID_F[fCell];
    maxVertexID = (indexToVertexID[index] > maxVertexID) ? indexToVertexID[index] : maxVertexID;
  }

  MPI_Allreduce(&maxVertexID, &maxGlobalVertexID, 1, MPI_INT, MPI_MAX, comm);
  globalVertexStride = maxGlobalVertexID;


  int vertexColumnShift = (Ordering == 1) ? 1 : globalVertexStride;
  int vertexLayerShift = (Ordering == 0) ? 1 : nLayers + 1;
  dirichletNodesIDs.clear();
  dirichletNodesIDs.reserve(nVertices); //need to improve storage efficiency
  isVertexBoundary.assign(nVertices, false);
  for (int index = 0; index < nVertices; index++) {
    int fCell = vertexToFCell[index];
    for(int il=0; il< nLayers+1; ++il)
    {
      int imask_F = il+(nLayers+1)*fCell;
      if((dirichletCellsMask_F[imask_F]!=0) || isPinnedWallCell[fCell])
        dirichletNodesIDs.push_back((nLayers-il)*vertexColumnShift+indexToVertexID[index]*vertexLayerShift);
    }

    int nEdg = nEdgesOnCells_F[fCell];
    int j = 0;
    bool isBoundary;
    do {
      int fVertex = verticesOnCell_F[maxNEdgesOnCell_F * fCell + j++] - 1;
      assert(fVertex<nVertices_F);
      isBoundary = !(verticesMask_F[fVertex] & dynamic_ice_bit_value);
    } while ((j < nEdg) && (!isBoundary));
    isVertexBoundary[index] = isBoundary;
  }

  // because we change the ownership of some vertices, we need to first communicate back to the processors that used to own those vertices
  // the data of the newly owned vertices. We do this by defining "reversed" send and receive lists, communicate back using that list, and
  // then communicate forward with the usual send and receive lists.
  // We could join these two step in one communication, but for the moment we do that separately.
  // We need to communicate info about the vertices when we get the ice velocity on vertices form the velocity solver/

  createReverseExchangeLists(sendCellsListReversed, recvCellsListReversed, verticesProcIds, indexToCellID_F, recvCellsList_F);

  //construct the local vector vertices on triangles making sure the area is positive
  verticesOnTria.resize(nTriangles * 3);
  double x[3], y[3], z[3];
  for (int index = 0; index < nTriangles; index++) {
    int iTria = triangleToFVertex[index];

    for (int j = 0; j < 3; j++) {
      int iCell = cellsOnVertex_F[3 * iTria + j] - 1;
      assert(iCell<nCells_F);
      verticesOnTria[3 * index + j] = fCellToVertex[iCell];
      x[j] = xCell_F[iCell];
      y[j] = yCell_F[iCell];
      //  z[j] = zCell_F[iCell];
    }
    if (signedTriangleArea(x, y) < 0)
      std::swap(verticesOnTria[3 * index + 1], verticesOnTria[3 * index + 2]);
  }

  verticesOnEdge.resize(2 * nEdges);
  for (int index = 0; index < nEdges; index++) {
    int fEdge = edgeToFEdge[index];
    int fCell1 = cellsOnEdge_F[2 * fEdge] - 1;
    int fCell2 = cellsOnEdge_F[2 * fEdge + 1] - 1;
    assert((fCell1<nCells_F) && (fCell2<nCells_F));
    verticesOnEdge[2 * index] = fCellToVertex[fCell1];
    verticesOnEdge[2 * index + 1] = fCellToVertex[fCell2];
  }


  //call the velocity solver only on procs owning some FE triangles
  if (isDomainEmpty)
    return;

  velocity_solver_compute_2d_grid__(reducedComm);
}

void velocity_solver_extrude_3d_grid(double const* levelsRatio_F) {

  if (isDomainEmpty)
    return;

  layersRatio.resize(nLayers);
  // !!Indexing of layers is reversed
  for (int i = 0; i < nLayers; i++)
    layersRatio[i] = levelsRatio_F[nLayers - 1 - i];

  levelsNormalizedThickness.resize(nLayers + 1);

  levelsNormalizedThickness[0] = 0;
  for (int i = 0; i < nLayers; i++)
    levelsNormalizedThickness[i + 1] = levelsNormalizedThickness[i]
        + layersRatio[i];

  //construct the local vector of coordinates
  std::vector<double> verticesCoords(3 * nVertices);

  for (int index = 0; index < nVertices; index++) {
    int iCell = vertexToFCell[index];
    verticesCoords[index * 3] = xCell_F[iCell] / unit_length;
    verticesCoords[index * 3 + 1] = yCell_F[iCell] / unit_length;
    verticesCoords[index * 3 + 2] = zCell_F[iCell] / unit_length;
  }

  std::vector<std::vector<int>> procsSharingVertices(nVertices);
  for(int i=0; i< nVertices; i++)
    procsSharingVertex(i, procsSharingVertices[i]);


  std::vector<int> iceMarginEdgesGIds(iceMarginEdgesLIds.size());
  for (int i=0; i< iceMarginEdgesGIds.size(); ++i) {
    iceMarginEdgesGIds[i] = indexToEdgeID[iceMarginEdgesLIds[i]];
  }

  velocity_solver_extrude_3d_grid__(nLayers, globalTriangleStride, globalVertexStride,
      globalEdgeStride, Ordering, reducedComm, indexToVertexID, vertexProcIDs,
      verticesCoords, verticesOnTria, procsSharingVertices, isBoundaryEdge,
      trianglesOnEdge, verticesOnEdge, indexToEdgeID,
      indexToTriangleID, dirichletNodesIDs, iceMarginEdgesGIds);
  }

// Function to set up how the MPAS log file will be used by Albany
void interface_init_log(){
  int me, tasks;
  MPI_Comm_rank(comm, &me);
  MPI_Comm_size(comm, &tasks);

  char fname[128];
  char oformat[128];

  strcpy(oformat, "log.albany.");

  if(tasks < 1E4) {
     strcat(oformat, "%4.4i");
  }
  else if (tasks < 1E5) {
     strcat(oformat, "%5.5i");
  }
  else if (tasks < 1E6) {
     strcat(oformat, "%6.6i");
  }
  else if (tasks < 1E7) {
     strcat(oformat, "%7.7i");;
  }
  else if (tasks < 1E8) {
     strcat(oformat, "%8.8i");
  }
  else if (tasks < 1E9) {
     strcat(oformat, "%9.9i");
  }
  else {
     if(me == 0){
       fprintf(stderr, "Error opening Albany stdout for 1E9 tasks or more\n");
     }
     return;
  }
  strcat(oformat, ".out");

  sprintf(albany_log_filename, oformat, me);

  Interface_stdout = open(albany_log_filename, O_CREAT|O_WRONLY|O_TRUNC,0644);
  if(Interface_stdout >=  0) {
     write(Interface_stdout, "-- Beginning log file for output from Albany velocity solver --", 63);
     write(Interface_stdout, " ", 1);
     fsync(Interface_stdout);
  } else {
    std::cerr << "Error opening Albany stdout file." << std::endl;
  }

}

// Function to redirect Albany stdout to the MPAS log file
void interface_redirect_stdout(int const* iTimestep) {
  /* Save current stdout for use later */
  //fsync(Interface_stdout);
  fflush(stdout);
  fflush(stderr);
  original_stdout = dup(1);
  original_stderr = dup(2);
  dup2(Interface_stdout, 1);
  dup2(Interface_stdout, 2);
  if (*iTimestep >= 0) {
    std::cout << std::endl;
    std::cout << std::endl;
    std::cout << "--- Beginning Albany velocity solve for timestep " << *iTimestep << " ---" << std::endl;
    std::cout << std::endl;
  }
}


// Function to return to stdout to its previous location
void interface_reset_stdout() {
  /* Restore stdout */
     //fsync(Interface_stdout);
  fflush(stdout);
  fflush(stderr);
  dup2(original_stdout, 1);
  dup2(original_stderr, 2);
  close(original_stdout);
  close(original_stderr);
}


}

//This function computes the normal velocity on the edges midpoints of MPAS 2d cells.
//The function rely on the assumption that the locations of the edges midpoints are inside the union of the triangles that share the dual of that edge.
//The normal velocity is computed assuming to have linear/bilinear finite elements on the prisms.
//The normal velocity will be second order accurate for other finite elements (e.g. linear or quadratic on Tetrahedra).

void get_prism_velocity_on_FEdges(double * uNormal,
    const std::vector<double>& velocityOnCells,
    const std::vector<int>& edgeToFEdge) {

  //using layout of velocityOnCells
  int columnShift = 1;
  int layerShift = (nLayers + 1);

  UInt nPoints3D = nCells_F * (nLayers + 1);

  for (int iEdge = 0; iEdge < nEdgesSolve_F; iEdge++) {
    int iCell0 = cellsOnEdge_F[2 * iEdge] - 1;
    int iCell1 = cellsOnEdge_F[2 * iEdge + 1] - 1;

    //skip computing velocity on edge if its neighboring cells are not valid
    if((iCell0 >= nCells_F) || (iCell1 >= nCells_F))
      continue; 

    //computing normal to the cell edge (dual of triangular edge)
    double nx = xCell_F[iCell1] - xCell_F[iCell0];
    double ny = yCell_F[iCell1] - yCell_F[iCell0];
    double n = sqrt(nx * nx + ny * ny);
    nx /= n;
    ny /= n;

    //identifying triangles that shares the edge
    ID fVertex0 = verticesOnEdge_F[2 * iEdge] - 1;
    ID fVertex1 = verticesOnEdge_F[2 * iEdge + 1] - 1;

    if((fVertex0 >= nVertices_F) || (fVertex1 >= nVertices_F))
      continue;

    int iTria0 = fVertexToTriangleID[fVertex0];
    int iTria1 = fVertexToTriangleID[fVertex1];
    if((iTria0 == NotAnId) && (iTria1 == NotAnId)) 
      continue;

    double t0[2*3], t1[2*3]; //t0[0] contains the x-coords of vertices of triangle 0 and t0[1] its y-coords.
    if(iTria0 != NotAnId) {
      for (int j = 0; j < 3; j++) {
        int iCell = cellsOnVertex_F[3 * fVertex0 + j] - 1;
        assert(iCell < nCells_F);
        t0[0 + 2 * j] = xCell_F[iCell];
        t0[1 + 2 * j] = yCell_F[iCell];
      }
    }
    if(iTria1 != NotAnId) {
      for (int j = 0; j < 3; j++) {
        int iCell = cellsOnVertex_F[3 * fVertex1 + j] - 1;
        assert(iCell < nCells_F);
        t1[0 + 2 * j] = xCell_F[iCell];
        t1[1 + 2 * j] = yCell_F[iCell];
      }
    }

    //getting triangle circumcenters (vertices of MPAS cells).
    double bcoords[3];

    ID iCells[3]; //iCells[k] is the array of cells indexes of triangle k on iEdge

    //computing midpoint of fortran edge
    double e_mid[2];
    e_mid[0] =  0.5*(xVertex_F[fVertex0] + xVertex_F[fVertex1]);
    e_mid[1] =  0.5*(yVertex_F[fVertex0] + yVertex_F[fVertex1]);

    if((iTria0 != NotAnId) && belongToTria(e_mid, t0, bcoords)) {
        // triangle1 is in the mesh  AND midpoint is in triangle1
        for (int j = 0; j < 3; j++)
          iCells[j] = cellsOnVertex_F[3 * fVertex0 + j] - 1;
    } else if((iTria1 != NotAnId) && belongToTria(e_mid, t1, bcoords)) {
      //triangle2 is in the mesh  AND midpoint is in triangle2
      for (int j = 0; j < 3; j++)
        iCells[j] = cellsOnVertex_F[3 * fVertex1 + j] - 1;
    } else if((iTria0 == NotAnId) || (iTria1 == NotAnId)) { //is on Boundary
      //edge is on boundary and wasn't found by previous two cases
      //For boundary edges one of the two triangles sharing the edge won't be part of the velocity solver's mesh and the dynamic_ice_bit_value will be 0.

      //Compute iCells containing the vertices of the triangle that is part of the mesh and bcoords the corresponding barycentric coordinates
      if(iTria0 != NotAnId) { 
        belongToTria(e_mid, t0, bcoords);
        for (int j = 0; j < 3; j++)
          iCells[j] = cellsOnVertex_F[3 * fVertex0 + j] - 1;
      } else { // iTria1 != NotAnId
        belongToTria(e_mid, t1, bcoords);
        for (int j = 0; j < 3; j++)
          iCells[j] = cellsOnVertex_F[3 * fVertex1 + j] - 1;
      }

      //We modify the barycentric coordinates so that they will be all non-negative (corresponding to a point on the triangle edge).
      double sum(0);
      for(int j=0; j<3; j++) {
        bcoords[j] = std::max(0.,bcoords[j]);
        sum += bcoords[j];
      }
      //Scale the coordinates so that they sum to 1.
      for(int j=0; j<3; j++)
        bcoords[j] /= sum;
    } else { //error, edge midpont does not belong to either triangle
      std::cout << "Error, edge midpont does not belong to either triangle" << std::endl;

      for (int j = 0; j < 3; j++)
        std::cout << "("<<t0[0 + 2 * j]<<","<<t0[1 + 2 * j]<<") ";
      std::cout <<std::endl;
      for (int j = 0; j < 3; j++)
        std::cout << "("<<t1[0 + 2 * j]<<","<<t1[1 + 2 * j]<<") ";
      std::cout <<"\n midpoint: ("<<e_mid[0]<<","<<e_mid[1]<<")"<<std::endl;
      exit(1);
    }

    for (int il = 0; il < nLayers+1; il++) { //loop over layers
      int ilReversed = nLayers - il;
      int index = iEdge * (nLayers+1) + ilReversed;
      uNormal[index] = 0;
      for(int j=0; j<3; ++j) {
        ID iCell3D = il * columnShift + layerShift * iCells[j];
        //contribution of x component of velocity at the edge midpoint
        uNormal[index] += bcoords[j] * nx * velocityOnCells[iCell3D];
        //getting IDs for y component of velocities
        iCell3D += nPoints3D;
        //contribution of y component of velocity at the edge midpoint
        uNormal[index] += bcoords[j] * ny * velocityOnCells[iCell3D];
      }
    } //end loop over layers
  } //loop over edges
}

void mapVerticesToCells(const std::vector<double>& velocityOnVertices,
    double* velocityOnCells, int fieldDim, int numLayers, int ordering) {
  int lVertexColumnShift = (ordering == 1) ? 1 : nVertices;
  int vertexLayerShift = (ordering == 0) ? 1 : numLayers + 1;

  int nVertices3D = nVertices * (numLayers + 1);

  // 0 entire field so no values from previous solve are left behind
  // if the ice extent has retreated.
  std::fill(velocityOnCells, velocityOnCells + nCells_F * (numLayers+1) * fieldDim, 0.);

  for (UInt j = 0; j < nVertices3D; ++j) {
    int ib = (ordering == 0) * (j % lVertexColumnShift)
        + (ordering == 1) * (j / vertexLayerShift);
    int il = (ordering == 0) * (j / lVertexColumnShift)
        + (ordering == 1) * (j % vertexLayerShift);

    int iCell = vertexToFCell[ib];
    int cellIndex = iCell * (numLayers + 1) + il;
    int vertexIndex = j;
    for (int dim = 0; dim < fieldDim; dim++) {
      velocityOnCells[cellIndex] = velocityOnVertices[vertexIndex];
      cellIndex += nCells_F * (numLayers + 1);
      vertexIndex += nVertices3D;
    }
  }

  for (int dim = 0; dim < fieldDim; dim++) {
    allToAll(&velocityOnCells[dim * nCells_F * (numLayers + 1)],
        &sendCellsListReversed, &recvCellsListReversed, (numLayers + 1));
    allToAll(&velocityOnCells[dim * nCells_F * (numLayers + 1)],
        sendCellsList_F, recvCellsList_F, (numLayers + 1));
  }
}


void createReverseExchangeLists(exchangeList_Type& sendListReverse_F,
    exchangeList_Type& receiveListReverse_F,
    const std::vector<int>& newProcIds, const int* indexToID_F, exchangeList_Type const * recvList_F) {
  sendListReverse_F.clear();
  receiveListReverse_F.clear();
  std::map<int, std::map<int, int> > sendMap, receiveMap;
  int nFEntities = newProcIds.size();
  std::vector<int> procIds(nFEntities);
  getProcIds(procIds, recvList_F);
  int me;
  MPI_Comm_rank(comm, &me);
  for (int fEntity = 0; fEntity < nFEntities; fEntity++) {
    if ((procIds[fEntity] != me) && (newProcIds[fEntity] == me)) {
      sendMap[procIds[fEntity]].insert(
        std::make_pair(indexToID_F[fEntity], fEntity));
    }
  }

  for (std::map<int, std::map<int, int> >::const_iterator it = sendMap.begin();
      it != sendMap.end(); it++) {
    std::vector<int> sendVec(it->second.size());
    int i = 0;
    for (std::map<int, int>::const_iterator iter = it->second.begin();
        iter != it->second.end(); iter++)
      sendVec[i++] = iter->second;
    sendListReverse_F.push_back(
        exchange(it->first, &sendVec[0], &sendVec[0] + sendVec.size()));
  }

  for (int fEntity = 0; fEntity < nFEntities; fEntity++) {
    if((procIds[fEntity] == me) && (newProcIds[fEntity] != NotAnId) && (newProcIds[fEntity] != me)) {
      receiveMap[newProcIds[fEntity]].insert(
        std::make_pair(indexToID_F[fEntity], fEntity));
    }
  }

  for (std::map<int, std::map<int, int> >::const_iterator it =
      receiveMap.begin(); it != receiveMap.end(); it++) {
    std::vector<int> receiveVec(it->second.size());
    int i = 0;
    for (std::map<int, int>::const_iterator iter = it->second.begin();
        iter != it->second.end(); iter++)
      receiveVec[i++] = iter->second;
    receiveListReverse_F.push_back(
        exchange(it->first, &receiveVec[0],
            &receiveVec[0] + receiveVec.size()));
  }
}

void mapCellsToVertices(const std::vector<double>& velocityOnCells,
    std::vector<double>& velocityOnVertices, int fieldDim, int numLayers,
    int ordering) {
  int lVertexColumnShift = (ordering == 1) ? 1 : nVertices;
  int vertexLayerShift = (ordering == 0) ? 1 : numLayers + 1;

  int nVertices3D = nVertices * (numLayers + 1);
  for (UInt j = 0; j < nVertices3D; ++j) {
    int ib = (ordering == 0) * (j % lVertexColumnShift)
        + (ordering == 1) * (j / vertexLayerShift);
    int il = (ordering == 0) * (j / lVertexColumnShift)
        + (ordering == 1) * (j % vertexLayerShift);

    int iCell = vertexToFCell[ib];
    int cellIndex = iCell * (numLayers + 1) + il;
    int vertexIndex = j;
    for (int dim = 0; dim < fieldDim; dim++) {
      velocityOnVertices[vertexIndex] = velocityOnCells[cellIndex];
      cellIndex += nCells_F * (numLayers + 1);
      vertexIndex += nVertices3D;
    }
  }
}

double signedTriangleArea(const double* x, const double* y) {
  double u[2] = { x[1] - x[0], y[1] - y[0] };
  double v[2] = { x[2] - x[0], y[2] - y[0] };

  return 0.5 * (u[0] * v[1] - u[1] * v[0]);
}

double signedTriangleAreaOnSphere(const double* x, const double* y,
    const double *z) {
  double u[3] = { x[1] - x[0], y[1] - y[0], z[1] - z[0] };
  double v[3] = { x[2] - x[0], y[2] - y[0], z[2] - z[0] };

  double crossProduct[3] = { u[1] * v[2] - u[2] * v[1], u[2] * v[0]
      - u[0] * v[2], u[0] * v[1] - u[1] * v[0] };
  double area = 0.5
      * std::sqrt(
          crossProduct[0] * crossProduct[0] + crossProduct[1] * crossProduct[1]
              + crossProduct[2] * crossProduct[2]);
  return
      (crossProduct[0] * x[0] + crossProduct[1] * y[0] + crossProduct[2] * z[0]
          > 0) ? area : -area;
}



// Statistics over the dynamic (Albany-active) edge-neighbors of MPAS cell fCell, used by the
// 'flat-cliff' FEM extension.  Geometry is in Albany units (km).
struct DynamicNeighborStats {
  int count = 0;
  double minElev = 1e10;   // lowest surface elevation
  double meanElev = 0.0;   // mean surface elevation
  double meanThick = 0.0;  // mean thickness
  double meanDist = 0.0;   // mean distance between cell centers, km
  double maxMarineCliffElev = -1e10;  // highest surface of a grounded neighbor whose bed is below sea level
};

// Distance [m] between the centers of MPAS cells c0 and c1 (used by the land downhill limit).
static double cellDistance(int c0, int c1) {
  const double dx = xCell_F[c1] - xCell_F[c0];
  const double dy = yCell_F[c1] - yCell_F[c0];
  const double dz = zCell_F[c1] - zCell_F[c0];
  return std::sqrt(dx * dx + dy * dy + dz * dz);
}

static DynamicNeighborStats dynamicNeighborStats(int fCell,
    double const* lowerSurface_F, double const* thickness_F, double const* bedTopography_F) {
  DynamicNeighborStats stats;
  int nEdg = nEdgesOnCells_F[fCell];
  for (int j = 0; j < nEdg; j++) {
    int fEdge = edgesOnCell_F[maxNEdgesOnCell_F * fCell + j] - 1;
    if ((fEdge < 0) || (fEdge >= nEdges_F))
      continue;
    int c0 = cellsOnEdge_F[2 * fEdge] - 1;
    int c1 = cellsOnEdge_F[2 * fEdge + 1] - 1;
    if ((c0 < 0) || (c1 < 0) || (c0 >= nCells_F) || (c1 >= nCells_F))
      continue;
    int c = (c0 == fCell) ? c1 : c0;
    if (!(cellsMask_F[c] & dynamic_ice_bit_value))
      continue;
    double elev = (lowerSurface_F[c] + thickness_F[c]) / unit_length;
    double dx = xCell_F[c] - xCell_F[fCell];
    double dy = yCell_F[c] - yCell_F[fCell];
    double dz = zCell_F[c] - zCell_F[fCell];
    stats.count++;
    stats.minElev = std::min(stats.minElev, elev);
    stats.meanElev += elev;
    stats.meanThick += thickness_F[c] / unit_length;
    stats.meanDist += std::sqrt(dx * dx + dy * dy + dz * dz) / unit_length;
    // A marine cliff: grounded (by flotation) on a bed below sea level (0, as elsewhere here).
    // Ice exactly at flotation counts as floating, as in li_calculate_mask.
    if ((bedTopography_F[c] < 0.0) && (rho_ice * thickness_F[c] > -rho_ocean * bedTopography_F[c]))
      stats.maxMarineCliffElev = std::max(stats.maxMarineCliffElev, elev);
  }
  if (stats.count > 0) {
    stats.meanElev /= stats.count;
    stats.meanThick /= stats.count;
    stats.meanDist /= stats.count;
  }
  return stats;
}

// Mean of the MPAS cell field field_F over the dynamic edge-neighbors of cell fCell that are
// grounded by flotation (sea level at 0; ice exactly at flotation counts as floating, as in
// li_calculate_mask), or over all dynamic neighbors if none is grounded.
// Used by 'flat-cliff' to give a grounded-cliff extension node the basal properties of the ice
// it continues, rather than those of the ice-free ocean cell it occupies.
static double groundedNeighborMean(int fCell, double const* field_F,
    double const* thickness_F, double const* bedTopography_F) {
  double sumGrounded = 0.0, sumAll = 0.0;
  int nGrounded = 0, nAll = 0;
  int nEdg = nEdgesOnCells_F[fCell];
  for (int j = 0; j < nEdg; j++) {
    int fEdge = edgesOnCell_F[maxNEdgesOnCell_F * fCell + j] - 1;
    if ((fEdge < 0) || (fEdge >= nEdges_F))
      continue;
    int c0 = cellsOnEdge_F[2 * fEdge] - 1;
    int c1 = cellsOnEdge_F[2 * fEdge + 1] - 1;
    if ((c0 < 0) || (c1 < 0) || (c0 >= nCells_F) || (c1 >= nCells_F))
      continue;
    int c = (c0 == fCell) ? c1 : c0;
    if (!(cellsMask_F[c] & dynamic_ice_bit_value))
      continue;
    sumAll += field_F[c];
    nAll++;
    if (rho_ice * thickness_F[c] > -rho_ocean * bedTopography_F[c]) {
      sumGrounded += field_F[c];
      nGrounded++;
    }
  }
  if (nGrounded > 0)
    return sumGrounded / nGrounded;
  return (nAll > 0) ? sumAll / nAll : field_F[fCell];
}


void importFields(std::vector<std::pair<int, int> >& marineBdyExtensionMap,
    double const* bedTopography_F, double const * lowerSurface_F, double const * thickness_F,
    double const * beta_F, double const* stiffnessFactor_F, double const* effecPress_F, double const* muFriction_F,
    double const* bedRoughnessRC_F, double const* bulkFriction_F, double const* basalDebris_F,
    double const * temperature_F, double const * smb_F, double eps) {

  int vertexLayerShift = (Ordering == 0) ? 1 : nLayers + 1;
  elevationData.assign(nVertices, 1e10);
  thicknessData.assign(nVertices, 1e10);
  bedTopographyData.assign(nVertices, 1e10);
  if (beta_F != 0)
    betaData.assign(nVertices, 1e10);
  if (stiffnessFactor_F != 0)
    stiffnessFactorData.assign(nVertices, 1.0);
  if (effecPress_F != 0)
    effecPressData.assign(nVertices, 1e10);
  if (muFriction_F!= 0)
    muFrictionData.assign(nVertices, 1e10);
  if (bedRoughnessRC_F!= 0)
    bedRoughnessData.assign(nVertices, 1e10);
  if (bulkFriction_F != 0)
    bulkFrictionData.assign(nVertices, 1e10);
  if (basalDebris_F != 0)
    basalDebrisData.assign(nVertices, 1e10);
  if(temperature_F != 0)
    temperatureDataOnPrisms.assign(nLayers * nTriangles, 1e10);
  if (smb_F != 0)
    smbData.assign(nVertices, 1e10);


  //import fields
  for (int index = 0; index < nVertices; index++) {
    int iCell = vertexToFCell[index];
    thicknessData[index] = std::max(thickness_F[iCell] / unit_length, eps);
    bedTopographyData[index] = bedTopography_F[iCell] / unit_length;
    elevationData[index] = lowerSurface_F[iCell] / unit_length + thicknessData[index];
    if (beta_F != 0)
      betaData[index] = beta_F[iCell] / unit_length;
    if (smb_F != 0)
      smbData[index] = smb_F[iCell] * secondsInAYear/rho_ice;
    if (stiffnessFactor_F != 0)
      stiffnessFactorData[index] = stiffnessFactor_F[iCell];
    if (effecPress_F != 0)
      effecPressData[index] = effecPress_F[iCell] / unit_length;  
    if (muFriction_F != 0)
      muFrictionData[index] = muFriction_F[iCell];
    if (bedRoughnessRC_F != 0)
      bedRoughnessData[index] = bedRoughnessRC_F[iCell] / unit_length;
    if (bulkFriction_F != 0)
      bulkFrictionData[index] = bulkFriction_F[iCell];
    if (basalDebris_F != 0)
      basalDebrisData[index] = basalDebris_F[iCell];
  }

  int lElemColumnShift = (Ordering == 1) ? 1 : nTriangles;
  int elemLayerShift = (Ordering == 0) ? 1 : nLayers;
  if(temperature_F != 0) {
    for (int index = 0; index < nTriangles; index++) {
      for (int il = 0; il < nLayers; il++) {
        double temperature = 0;
        int ilReversed = nLayers - il - 1;
        int nPoints = 0;
        for (int iVertex = 0; iVertex < 3; iVertex++) {
      int v = verticesOnTria[iVertex + 3 * index];
      int iCell = vertexToFCell[v];
      //compute temperature by averaging temperature values of triangles vertices where ice is present
      // Note that thermal_thickness_limit was imported in Albany units (km) but thickness_F is still in 
      // MPAS units (m), so thermal_thickness_limit is being scaled back to MPAS units for this comparison.
      if (thickness_F[iCell] > thermal_thickness_limit * unit_length) {
        temperature += temperature_F[iCell * nLayers + ilReversed];
        nPoints++;
         }
        }
        if (nPoints == 0)  //if triangle is in an ice-free area, set the temperature to T0
      temperatureDataOnPrisms[index*elemLayerShift + il*lElemColumnShift] = T0;
        else
      temperatureDataOnPrisms[index*elemLayerShift + il*lElemColumnShift] = temperature / nPoints;
      }
    }
  }

  //extend thickness and elevation data to the border for marine vertices
  marineBdyExtensionMap.clear();
  marineBdyExtensionMap.reserve(nVertices);

  for (int iV = 0; iV < nVertices; iV++) {
    int fCell = vertexToFCell[iV];
    bool isDynamicIceVertex = cellsMask_F[fCell] & dynamic_ice_bit_value;

    // Loop over boundary vertices to correctly extend relevant fields
    // Note, isDynamicIceVertex is typically true in the interior of the FE mesh and false at the boundary
    // However, isDynamicIceVertex can be false at interior points. This happens if there is narrow (one MPAS cell width) tongue
    // without ice surrounded by ice. After the extension the tongue will be part of the FE mesh,
    // and we need to properly extend the fields there as well.
    if (!isDynamicIceVertex) {
      if(bedTopographyData[iV]<0) {
        // -- marine margin --
        // Identify the lowest elevation neighboring cell with ice
        // Scalar values will be mapped from that location to here.
        double elevTemp =1e10;
        int nEdg = nEdgesOnCells_F[fCell];
        int neighbor_cell = -1;
        for (int j = 0; j < nEdg; j++) {
          int fEdge = edgesOnCell_F[maxNEdgesOnCell_F * fCell + j] - 1;
          //skip if edge is not valid
          if(fEdge >= nEdges_F)
            continue;

          int c0 = cellsOnEdge_F[2 * fEdge] - 1;
          int c1 = cellsOnEdge_F[2 * fEdge + 1] - 1;

          //skip if either of neighboring cells is zero
          if((c0 >= nCells_F) || (c1 >= nCells_F))
            continue;
            
          int c = (fCellToVertex[c0] == iV) ? c1 : c0;
          if((cellsMask_F[c] & dynamic_ice_bit_value)) {
            double elev = thickness_F[c] + lowerSurface_F[c]; // - 1e-8*std::sqrt(pow(xCell_F[c0],2)+std::pow(yCell_F[c0],2));
            if (elev < elevTemp) {
              elevTemp = elev;
              neighbor_cell = c;
            }
          }
        }
        // check if we didn't assign anything.  This occurs if this node has no neighbors with (dynamic) ice.
        // This should not ever occur, but including the check just to be safe.
        if (neighbor_cell != -1) {
          marineBdyExtensionMap.push_back(std::make_pair(iV,neighbor_cell));
        } else {
          std::cout << "WARNING: vertex with ID " << indexToVertexID[iV] <<
              " is not connected to active ice." << std::endl;
          // Check that this margin location is not below sea level!
          thicknessData[iV] = eps*3.0; // insert special value here to make identifying these points easier in exo output
          elevationData[iV] = (1.0 - rho_ice / rho_ocean) * thicknessData[iV];  // floating surface
        }
      } else {
        // -- nonmarine (terrestrial) margin -- (extend to zero thickness)

        // First assign standard values for terrestrial margin extension.
        // Under 'ismip6-era' these are the final values; under every other method
        // ('ismip7-era', 'flat-cliff', 'ismip6-era-landcap') they may be adjusted below.
        thicknessData[iV] = eps;
        elevationData[iV] = bedTopographyData[iV]+eps;

        if (femExtensionMethod != FEM_EXT_ISMIP6_ERA) {
          // All methods but 'ismip6-era': we want to avoid smearing ice up a cliff if the ice-free
          // neighbor has a higher elevation than the last cell with ice.  But we still need
          // the thickness to ramp to zero to avoid an erroneous ice cliff.
          // Instead, if necessary, adjust so the surface elevation cannot be higher than the
          // last cell with ice, i.e., for the FEM mesh, remove the mountainside and have the
          // topography not exceed the neighbor (because surface = topography where thickness
          // goes to zero).
          // In 2d, this first ice-free cell may have multiple neighbors with ice that have different
          // surface elevations.  To avoid surface slope directing flow out of the glacier
          // (which would really be uphill on the true topography), make sure the modified surface slope
          // is zero for the *highest* of the neighbors with ice

          // Check if all dynamic ice neighbors have lower surface elevation
          double highestNeighboringElev = -1e10;
          int nEdg = nEdgesOnCells_F[fCell];
          int neighbor_cell = -1;
          for (int j = 0; j < nEdg; j++) {
            int fEdge = edgesOnCell_F[maxNEdgesOnCell_F * fCell + j] - 1;
            //skip if edge is not valid
            if(fEdge >= nEdges_F)
              continue;

            int c0 = cellsOnEdge_F[2 * fEdge] - 1;
            int c1 = cellsOnEdge_F[2 * fEdge + 1] - 1;

            // Skip boundary sentinels and out-of-range neighboring cells.
            if ((c0 < 0) || (c1 < 0) || (c0 >= nCells_F) || (c1 >= nCells_F))
              continue;

            int c = (fCellToVertex[c0] == iV) ? c1 : c0;
            if((cellsMask_F[c] & dynamic_ice_bit_value)) {
              double elev = (thickness_F[c] + lowerSurface_F[c]) / unit_length;
              if (elev > highestNeighboringElev) {
                highestNeighboringElev = elev;
                neighbor_cell = c;
              }
            }
          }
          if (neighbor_cell > -1) {
            if (highestNeighboringElev < elevationData[iV]) {
               bedTopographyData[iV] = highestNeighboringElev - thicknessData[iV];;
               elevationData[iV] = bedTopographyData[iV] + thicknessData[iV];
            }
          }
        } // femExtensionMethod != FEM_EXT_ISMIP6_ERA

        // Optional downhill limit (any method; config_fem_land_downhill_slope_max), the counterpart of the cap above.
        // Where the bed falls away from the ice, e.g. below thin ice on a mountain peak or ridge, the thin column on
        // this node's own bed puts a steep surface drop onto a node with little basal resistance, which gives very fast
        // velocities there and at the dynamic ice next to it.  So raise the FEM bed (not the MPAS bed) until the
        // surface is no more than landDownhillSlopeMax times the distance below the surface of every dynamic neighbor,
        // but never above the lowest dynamic-neighbor surface: where this node lies between high ice (e.g. on a peak)
        // and much lower ice (e.g. an outlet glacier below it), raising it toward the high ice would build a cliff up
        // from the low ice (in an AIS 4 km test, a FEM bed raised by 1 km beside an outlet glacier).  So the limit
        // only raises a node that is below all of its dynamic neighbors, and never undoes the cap above.
        if (landDownhillSlopeMax > 0.0) {
          double lowestAllowedElev = -1e10;
          double lowestNeighborElev = 1e10;
          int nEdg = nEdgesOnCells_F[fCell];
          for (int j = 0; j < nEdg; j++) {
            int fEdge = edgesOnCell_F[maxNEdgesOnCell_F * fCell + j] - 1;
            if (fEdge >= nEdges_F)
              continue;
            int c0 = cellsOnEdge_F[2 * fEdge] - 1;
            int c1 = cellsOnEdge_F[2 * fEdge + 1] - 1;
            if ((c0 < 0) || (c1 < 0) || (c0 >= nCells_F) || (c1 >= nCells_F))
              continue;
            int c = (fCellToVertex[c0] == iV) ? c1 : c0;
            if (cellsMask_F[c] & dynamic_ice_bit_value) {
              const double neighborElev = (thickness_F[c] + lowerSurface_F[c]) / unit_length;
              const double dc = cellDistance(fCell, c) / unit_length;
              lowestAllowedElev = std::max(lowestAllowedElev, neighborElev - landDownhillSlopeMax * dc);
              lowestNeighborElev = std::min(lowestNeighborElev, neighborElev);
            }
          }
          lowestAllowedElev = std::min(lowestAllowedElev, lowestNeighborElev);
          if (lowestAllowedElev > elevationData[iV]) {
            bedTopographyData[iV] = lowestAllowedElev - thicknessData[iV];
            elevationData[iV] = lowestAllowedElev;
          }
        }

      } // else (nonmarine)
    } // is on margin (not dynamic vertex check)
  }  // vertex loop

  // Apply extension on marine margin
  for (std::vector<std::pair<int, int> >::iterator it = marineBdyExtensionMap.begin();
      it != marineBdyExtensionMap.end(); ++it) {
    int iv = it->first;
    int ic = it->second;

    double bed = bedTopographyData[iv]; // bed here
    double elev = -1e10;
    double thick = eps;

    if (femExtensionMethod == FEM_EXT_FLAT_CLIFF) {
      // 'flat-cliff' extension: continue the ice flat to the extension cell E and let
      // Albany's calving-front boundary condition carry the cliff force, with no ramp (a
      // ramp puts a large driving stress where there is little basal resistance).  Every
      // quantity is a continuous function of the dynamic neighbors, so E's geometry
      // does not jump when the ordering of the neighbors changes.
      DynamicNeighborStats stats = dynamicNeighborStats(vertexToFCell[iv], lowerSurface_F, thickness_F, bedTopography_F);
      if (stats.count == 0)  // cannot happen (ic is a dynamic neighbor), but don't use empty stats
        stats = {1, (lowerSurface_F[ic] + thickness_F[ic]) / unit_length,
                 (lowerSurface_F[ic] + thickness_F[ic]) / unit_length, thickness_F[ic] / unit_length, 0.0};

      // Surface: the lowest neighbor surface, so no neighbor sees a reverse slope.  But
      // where the neighbors differ a lot (e.g. steep grounded ice next to an ice shelf),
      // that value makes the surface step between them point out through the open corner
      // at E; so E may not lie more than flatCliffSlopeLimit * dc below the neighbors'
      // mean surface.
      elev = std::max(stats.minElev, stats.meanElev - flatCliffSlopeLimit * stats.meanDist);

      // Thickness: the neighbors' mean thickness, limited so the column neither extends
      // below the natural bed nor exceeds flotation at this surface (sea level at 0, as
      // elsewhere here).
      double floatThick = rho_ocean / (rho_ocean - rho_ice) * elev;
      thick = std::min(std::min(stats.meanThick, elev - bed), floatThick);

      // Whether a column is lighter than flotation at its surface, i.e. grounded if its base
      // reaches the bed.  A column at flotation is not: E next to floating ice only, taking
      // their mean surface and thickness (one floating neighbor, or identical ones), is exactly
      // at flotation in exact arithmetic, and without a tolerance roundoff would decide whether
      // it is a grounded cliff on a FEM bed raised to the shelf base (with 910/1028 kg/m^3 it
      // always was).  The relative tolerance is far above roundoff and far below any real
      // grounded cliff.
      const double flotationTol = 1.0e-10;
      auto lighterThanFlotation = [flotationTol](double h, double hFloat) {
        return h < hFloat - flotationTol * std::abs(hFloat);
      };
      bool blendedColumn = false;

      // Optional cliff-height limit.  A grounded column (lighter than flotation at its surface)
      // presents a subaerial cliff of height elev at the edge of the FE mesh, and the calving-
      // front force there grows with that height.  Grounded marine cliffs much more than about
      // 100 m above the water are not generally stable (marine ice-cliff instability), and MALI
      // has no parameterization for it, so between the start and end heights the column is
      // blended linearly, in both surface and thickness, toward a floating ramp to (near) zero
      // thickness; above the end height it is that ramp.  The height that sets the blend is the
      // tallest *marine* cliff next to E: a grounded neighbor whose bed is below sea level.  Thin
      // ice perched on a fjord wall (bed above sea level) can have a surface hundreds of meters
      // up, but it is not a marine cliff, and ramping E next to it puts a steep drop onto a
      // floating node (in a Helheim test this more than doubled the fast extension nodes
      // there).  The blended column is then made consistent with the natural bed by the same
      // rules as above, so it stays continuous as the cliff grows or shrinks.  Floating columns
      // are left alone.
      //
      // A blended column is a grounded cliff by construction, including the ramp itself (w = 1):
      // that is a near-zero column exactly at flotation, standing on a FEM bed raised to its
      // base, with the grounded neighbors' basal fields (below).  So the grounding line is at E,
      // the limit of the blend as w -> 1, rather than at a subgrid position anywhere in the
      // element that would depend on the details of the natural bed there (and with the grounding
      // line far from E the ramp would be nearly frictionless).  The flag makes this explicit:
      // with the flotation test alone, the ramp's thickness and flotation thickness are equal in
      // exact arithmetic and roundoff would decide.
      //
      // Known discontinuity: the blend is not continuous across flotation.  It applies only
      // when E's column is lighter than flotation, and maxMarineCliffElev counts only
      // grounded neighbors.  In deep water a column at flotation stands about 11% of its
      // thickness above the water (90-170 m for 800-1500 m of ice), so when E's column, or the
      // tallest marine neighbor, crosses flotation the weight w can jump between 0 and 1 and
      // E's thickness between the flat-cliff column and the near-zero ramp.  A continuous
      // version would taper w with each column's height above flotation.  It is not done here
      // because this blend is the configuration used and tested in ISMIP7 GIS runs (and an
      // AIS test where turning it off made fast near-flotation fronts far more frequent), and
      // changing it would change those results; a taper should be a separate, optional change.
      if ((flatCliffFreeboardRampEnd > 0.0) && lighterThanFlotation(thick, floatThick)) {
        double w = (stats.maxMarineCliffElev - flatCliffFreeboardRampStart) / (flatCliffFreeboardRampEnd - flatCliffFreeboardRampStart);
        w = std::min(1.0, std::max(0.0, w));
        if (w > 0.0) {
          const double hBlend = (1.0 - w) * thick + w * eps;
          elev = (1.0 - w) * elev + w * (1.0 - rho_ice / rho_ocean) * eps;
          floatThick = rho_ocean / (rho_ocean - rho_ice) * elev;
          thick = std::min(std::min(hBlend, elev - bed), floatThick);
          blendedColumn = true;
        }
      }

      // If the thickness cap is what limits it, the column is lighter than flotation but its
      // base lies above the natural bed.  That is a grounded cliff, so raise the FEM bed (not
      // the MPAS bed) to the column base to make it consistent.  Otherwise the column is
      // either grounded on the natural bed or floating, and the bed is unchanged.
      if ((thick < elev - bed) && (blendedColumn || lighterThanFlotation(thick, floatThick))) {
        bed = elev - thick;
        bedTopographyData[iv] = bed;

        // A grounded cliff at E would otherwise get the basal properties of the ice-free
        // ocean cell (e.g. no friction), so use those of the grounded ice it continues.
        // These are FEM inputs only; scaling matches the import loop above.
        const int fCellE = vertexToFCell[iv];
        if (beta_F != 0)
          betaData[iv] = groundedNeighborMean(fCellE, beta_F, thickness_F, bedTopography_F) / unit_length;
        if (effecPress_F != 0)
          effecPressData[iv] = groundedNeighborMean(fCellE, effecPress_F, thickness_F, bedTopography_F) / unit_length;
        if (muFriction_F != 0)
          muFrictionData[iv] = groundedNeighborMean(fCellE, muFriction_F, thickness_F, bedTopography_F);
        if (bedRoughnessRC_F != 0)
          bedRoughnessData[iv] = groundedNeighborMean(fCellE, bedRoughnessRC_F, thickness_F, bedTopography_F) / unit_length;
        if (bulkFriction_F != 0)
          bulkFrictionData[iv] = groundedNeighborMean(fCellE, bulkFriction_F, thickness_F, bedTopography_F);
        if (basalDebris_F != 0)
          basalDebrisData[iv] = groundedNeighborMean(fCellE, basalDebris_F, thickness_F, bedTopography_F);
      }
    } else if (femExtensionMethod == FEM_EXT_ISMIP7_ERA) {
      // check if loan cell bed is above sea level or not
      // Note: ic is a raw MPAS cell index (not an FE vertex index), so use bedTopography_F here.
      if (bedTopography_F[ic] / unit_length > 0.0) {
         // loan cell bed above sea level: assume the extension terminates at a thin ice shelf;
         //    this extension location would be where the glacier terminates at the ocean
         thick = eps;
         elev = std::max(bed+thick, (1.0 - rho_ice/rho_ocean)*thick);
      } else {
         // loan cell bed below sea level: assume this extension has the same elevation,
         // like a flat ice shelf or tidewater glacier
         elev = (lowerSurface_F[ic]+thickness_F[ic]) / unit_length; // elev from dynamic neighbor
         // assume elevation as given and adjust thickness if bed is too shallow here
         thick = std::min(rho_ocean/(rho_ocean-rho_ice)*elev, elev - bed);
         // but don't let be thicker than the loan cell!
         thick = std::min(thick, thickness_F[ic] / unit_length);
         // recalculate elev in case we adjusted it
         elev = std::max((1.0 - rho_ice / rho_ocean) * thick, bed + thick);
      }
    } else {
      // 'ismip6-era' (and 'ismip6-era-landcap') extension: assume elevation as given and
      // adjust thickness to avoid unphysical situations
      elev = (lowerSurface_F[ic]+thickness_F[ic]) / unit_length;
      thick = thickness_F[ic] / unit_length;
      thick = std::min(thick, elev - bed);
      thick = std::min(thick, rho_ocean/(rho_ocean-rho_ice)*elev);
    }

    if(thick < eps) { //thickness needs to be greater than eps
      thicknessData[iv] = eps;
      elevationData[iv] = std::max(bed+eps, (1.0 - rho_ice/rho_ocean)*eps);
    } else {
      thicknessData[iv] = thick;
      elevationData[iv] = elev;
    }
  } // map vector loop

  // Under 'flat-cliff' this pass is optional (config_fem_flat_cliff_mixed_ramp).  In GIS tests
  // the recurring 'flat-cliff' failure is a marine extension node whose only dynamic neighbor is
  // a tall grounded cliff, while it also touches floating non-dynamic ice (partly filled or
  // remnant front cells).  'flat-cliff' copies the cliff there, but this pass ramps the node to
  // zero, and those nodes were about 2-3 times slower under 'ismip7-era'.
  const bool applyMixedRamp = (femExtensionMethod == FEM_EXT_ISMIP7_ERA) ||
                              ((femExtensionMethod == FEM_EXT_FLAT_CLIFF) && flatCliffMixedRamp);
  if (applyMixedRamp) {
    // Do another pass.  For any extended marine margin
    // locations that are connected to any grounded neighbors but have at least one
    // floating neighbor, create a ramp down to zero thickness instead of whatever they
    // are currently doing.
    // This is to eliminate steep slopes on thick ice adjacent to floating ice which is
    // defenseless to protect itself from the longitudinal stress barrelling down at it.
    std::vector<int> marineRevisionList;
    marineRevisionList.clear();
    marineRevisionList.reserve(nVertices);

    for (std::vector<std::pair<int, int> >::iterator it = marineBdyExtensionMap.begin();
        it != marineBdyExtensionMap.end(); ++it) {
      int iv = it->first; // the extended cell
      int fCell = vertexToFCell[iv]; // fortran index for extended cell of interest

      // Check if this extended cell has any grounded neighbors and if it has any floating neighbors
      bool hasGroundNeigh = false;
      bool hasFloatNeigh = false;
      int nEdg = nEdgesOnCells_F[fCell];
      int neighbor_cell = -1;
      for (int j = 0; j < nEdg; j++) {
        int fEdge = edgesOnCell_F[maxNEdgesOnCell_F * fCell + j] - 1;
        //skip if edge is not valid
        if(fEdge >= nEdges_F)
          continue;
        int c0 = cellsOnEdge_F[2 * fEdge] - 1;
        int c1 = cellsOnEdge_F[2 * fEdge + 1] - 1;
        //skip if either of neighboring cells is zero
        if ((c0 < 0) || (c1 < 0) || (c0 >= nCells_F) || (c1 >= nCells_F))
          continue;
        int c = (fCellToVertex[c0] == iv) ? c1 : c0; // index to neighbor
        int cVertex = fCellToVertex[c];
        if (cVertex == NotAnId)
          continue;
        hasGroundNeigh = hasGroundNeigh || ((thicknessData[cVertex] >= eps) && (rho_ice * thicknessData[cVertex] >= -rho_ocean * bedTopographyData[cVertex]));
        hasFloatNeigh =  hasFloatNeigh  || ((thicknessData[cVertex] >= eps) && (rho_ice * thicknessData[cVertex] <  -rho_ocean * bedTopographyData[cVertex]));
      } // loop over neighboring edges
      if (hasGroundNeigh && hasFloatNeigh) {
        marineRevisionList.push_back(iv);
      }
    } // map vector loop ("do another pass")
    // Now loop through locations identified and apply the zero ramp
    for (const int iv : marineRevisionList) {
        // 'flat-cliff' may have raised the FEM bed of a grounded-cliff node and given it the
        // grounded neighbors' basal fields; a ramp sits on the natural bed with the node's own
        // basal fields, as imported (for 'ismip7-era' neither was ever changed).
        if (femExtensionMethod == FEM_EXT_FLAT_CLIFF) {
          const int fCellR = vertexToFCell[iv];
          bedTopographyData[iv] = bedTopography_F[fCellR] / unit_length;
          if (beta_F != 0) betaData[iv] = beta_F[fCellR] / unit_length;
          if (effecPress_F != 0) effecPressData[iv] = effecPress_F[fCellR] / unit_length;
          if (muFriction_F != 0) muFrictionData[iv] = muFriction_F[fCellR];
          if (bedRoughnessRC_F != 0) bedRoughnessData[iv] = bedRoughnessRC_F[fCellR] / unit_length;
          if (bulkFriction_F != 0) bulkFrictionData[iv] = bulkFriction_F[fCellR];
          if (basalDebris_F != 0) basalDebrisData[iv] = basalDebris_F[fCellR];
        }
        // modify existing thk,elev to create ramp to 0
        thicknessData[iv] = eps;
        elevationData[iv] = std::max(bedTopographyData[iv] + eps, (1.0 - rho_ice/rho_ocean)*eps);
    }
  } // applyMixedRamp
}


void import2DFieldsObservations(std::vector<std::pair<int, int> >& marineBdyExtensionMap,
            double const * thicknessUncertainty_F,
            double const * smbUncertainty_F,
            double const * bmb_F, double const * bmbUncertainty_F,
            double const * observedSurfaceVelocityX_F, double const * observedSurfaceVelocityY_F,
            double const * observedSurfaceVelocityUncertainty_F,
            double const * observedThicknessTendency_F, double const * observedThicknessTendencyUncertainty_F,
            // these last 2 thermal fields are not necessarily observations but
            // they are not needed except for exporting to ascii format, so including
            // them in this function.
            double const* surfaceAirTemperature_F, double const* basalHeatFlux_F,
            int const * indexToCellID_F) {

  thicknessUncertaintyData.assign(nVertices, 1e10);
  smbUncertaintyData.assign(nVertices, 1e10);
  bmbData.assign(nVertices, 1e10);
  bmbUncertaintyData.assign(nVertices, 1e10);
  observedVeloXData.assign(nVertices, 1e10);
  observedVeloYData.assign(nVertices, 1e10);
  observedVeloUncertaintyData.assign(nVertices, 1e10);
  observedDHDtData.assign(nVertices, 1e10);
  observedDHDtUncertaintyData.assign(nVertices, 1e10);
  surfaceAirTemperatureData.assign(nVertices, 1e10);
  basalHeatFluxData.assign(nVertices, 1e10);
  indexToCellIDData.assign(nVertices, -1);


  //import fields
  for (int index = 0; index < nVertices; index++) {
    int iCell = vertexToFCell[index];

    thicknessUncertaintyData[index] = thicknessUncertainty_F[iCell] / unit_length;
    smbUncertaintyData[index] = smbUncertainty_F[iCell] * secondsInAYear / rho_ice;
    bmbData[index] = bmb_F[iCell] * secondsInAYear / rho_ice;
    bmbUncertaintyData[index] = bmbUncertainty_F[iCell] * secondsInAYear / rho_ice;

    observedVeloXData[index] = observedSurfaceVelocityX_F[iCell] * secondsInAYear;
    observedVeloYData[index] = observedSurfaceVelocityY_F[iCell] * secondsInAYear;
    observedVeloUncertaintyData[index] = observedSurfaceVelocityUncertainty_F[iCell] * secondsInAYear;

    observedDHDtData[index] = observedThicknessTendency_F[iCell] * secondsInAYear;
    observedDHDtUncertaintyData[index] = observedThicknessTendencyUncertainty_F[iCell] * secondsInAYear;

    surfaceAirTemperatureData[index] = surfaceAirTemperature_F[iCell];
    basalHeatFluxData[index] = basalHeatFlux_F[iCell];

    indexToCellIDData[index] = indexToCellID_F[iCell];
  }
}

void exportDissipationHeat(double * dissipationHeat_F) {
  std::fill(dissipationHeat_F, dissipationHeat_F + nVertices_F * (nLayers), 0.);
  int lElemColumnShift = (Ordering == 1) ? 1 : indexToTriangleID.size();
  int elemLayerShift = (Ordering == 0) ? 1 : nLayers;
  for (int index = 0; index < nTriangles; index++) {
    for (int il = 0; il < nLayers; il++) {
      int ilReversed = nLayers - il - 1;
      int fVertex = triangleToFVertex[index];
      dissipationHeat_F[fVertex * nLayers + ilReversed] = dissipationHeatOnPrisms[index * elemLayerShift + il * lElemColumnShift];
    }
  }
#ifdef  changeTrianglesOwnership
  allToAll (dissipationHeat_F,  &sendVerticesListReversed, &recvVerticesListReversed, nLayers);
#endif
  allToAll (dissipationHeat_F,  sendVerticesList_F, recvVerticesList_F, nLayers);
}

void exportBodyForce(double * bodyForce_F) {
  std::fill(bodyForce_F, bodyForce_F + nVertices_F, 0.);
  for (int index = 0; index < nTriangles; index++) {
    int fVertex = triangleToFVertex[index];
    bodyForce_F[fVertex] = bodyForceOnBasalCell[index];
  }
#ifdef  changeTrianglesOwnership
  allToAll (bodyForce_F,  &sendVerticesListReversed, &recvVerticesListReversed, 1);
#endif
  allToAll (bodyForce_F,  sendVerticesList_F, recvVerticesList_F, 1);
}

void exportBeta(double * beta_F) {
  std::fill(beta_F, beta_F + nCells_F, 0.);
  for (int index = 0; index < nVertices; index++) {
    int fCell = vertexToFCell[index];
    beta_F[fCell] = betaData[index] * unit_length;
  }
#ifdef  changeTrianglesOwnership
  allToAll (beta_F,  &sendCellsListReversed, &recvCellsListReversed, 1);
#endif
  allToAll (beta_F,  sendCellsList_F, recvCellsList_F, 1);
}

void exportEffectivePressure(double * effecPress_F) {
  std::fill(effecPress_F, effecPress_F + nCells_F, 0.);
  for (int index = 0; index < nVertices; index++) {
    int fCell = vertexToFCell[index];
    effecPress_F[fCell] = effecPressData[index] * unit_length;
  }
#ifdef  changeTrianglesOwnership
  allToAll (effecPress_F,  &sendCellsListReversed, &recvCellsListReversed, 1);
#endif
  allToAll (effecPress_F,  sendCellsList_F, recvCellsList_F, 1);
}

void createReducedMPI(int nLocalEntities, MPI_Comm& reduced_comm_id) {
  int numProcs, me;
  if (reduced_comm_id != MPI_COMM_NULL)
    MPI_Comm_free(&reduced_comm_id);
  MPI_Group world_group_id, reduced_group_id;
  MPI_Comm_size(comm, &numProcs);
  MPI_Comm_rank(comm, &me);
  std::vector<int> haveElements(numProcs);
  int nonEmpty = int(nLocalEntities > 0);
  MPI_Allgather(&nonEmpty, 1, MPI_INT, &haveElements[0], 1, MPI_INT, comm);
  std::vector<int> ranks;
  reduced_ranks.assign(numProcs,-1);
  for (int i = 0; i < numProcs; i++) {
    if (haveElements[i]) {
      reduced_ranks[i] = ranks.size();
      ranks.push_back(i);
    }
  }

  MPI_Comm_group(comm, &world_group_id);
  MPI_Group_incl(world_group_id, ranks.size(), ranks.data(), &reduced_group_id);
  MPI_Comm_create(comm, reduced_group_id, &reduced_comm_id);
  MPI_Group_free(&reduced_group_id);
  MPI_Group_free(&world_group_id);
}

void getProcIds(std::vector<int>& field, int const * recvArray) {
  int me;
  MPI_Comm_rank(comm, &me);
  field.assign(field.size(), me);

  //unpack recvArray and set the proc rank into filed
  for (int i(1), procID, size; i < recvArray[0]; i += size) {
    procID = recvArray[i++];
    size = recvArray[i++];
    if (procID == me)
      continue;
    for (int k = i; k < i + size; k++)
      field[recvArray[k]] = procID;
  }
}

void getProcIds(std::vector<int>& field, exchangeList_Type const * recvList) {
  int me;
  MPI_Comm_rank(comm, &me);
  field.assign(field.size(), me);
  exchangeList_Type::const_iterator it;

  for (it = recvList->begin(); it != recvList->end(); ++it) {
    if (it->procID == me)
      continue;
    for (int k = 0; k < (int) it->vec.size(); k++)
      field[it->vec[k]] = it->procID;
  }
}

exchangeList_Type unpackMpiArray(int const * array) {
  exchangeList_Type list;
  for (int i(1), procID, size; i < array[0]; i += size) {
    procID = array[i++];
    size = array[i++];
    list.push_back(exchange(procID, &array[i], &array[i + size]));
  }
  return list;
}

void allToAll(std::vector<int>& field, int const * sendArray,
    int const * recvArray, int fieldDim) {
  exchangeList_Type sendList, recvList;

  //unpack sendArray and build the sendList class
  for (int i(1), procID, size; i < sendArray[0]; i += size) {
    procID = sendArray[i++];
    size = sendArray[i++];
    sendList.push_back(
        exchange(procID, &sendArray[i], &sendArray[i + size], fieldDim));
  }

  //unpack recvArray and build the recvList class
  for (int i(1), procID, size; i < recvArray[0]; i += size) {
    procID = recvArray[i++];
    size = recvArray[i++];
    recvList.push_back(
        exchange(procID, &recvArray[i], &recvArray[i + size], fieldDim));
  }

  int me;
  MPI_Comm_rank(comm, &me);

  exchangeList_Type::iterator it;
  for (it = recvList.begin(); it != recvList.end(); ++it) {
    if (it->procID == me)
      continue;
    MPI_Irecv(&(it->buffer[0]), it->buffer.size(), MPI_INT, it->procID,
        it->procID, comm, &it->reqID);
  }

  for (it = sendList.begin(); it != sendList.end(); ++it) {
    if (it->procID == me)
      continue;
    for (ID i = 0; i < it->vec.size(); i++)
      for (int iComp = 0; iComp < fieldDim; iComp++)
        it->buffer[fieldDim * i + iComp] = field[fieldDim * it->vec[i] + iComp];

    MPI_Isend(&(it->buffer[0]), it->buffer.size(), MPI_INT, it->procID, me,
        comm, &it->reqID);
  }

  for (it = recvList.begin(); it != recvList.end(); ++it) {
    if (it->procID == me)
      continue;
    MPI_Wait(&it->reqID, MPI_STATUS_IGNORE);

    for (int i = 0; i < int(it->vec.size()); i++)
      for (int iComp = 0; iComp < fieldDim; iComp++)
        field[fieldDim * it->vec[i] + iComp] = it->buffer[fieldDim * i + iComp];
  }

  for (it = sendList.begin(); it != sendList.end(); ++it) {
    if (it->procID == me)
      continue;
    MPI_Wait(&it->reqID, MPI_STATUS_IGNORE);
  }
}

void allToAll(std::vector<int>& field, exchangeList_Type const * sendList,
    exchangeList_Type const * recvList, int fieldDim) {
  int me;
  MPI_Comm_rank(comm, &me);

  for (int iComp = 0; iComp < fieldDim; iComp++) {
    exchangeList_Type::const_iterator it;
    for (it = recvList->begin(); it != recvList->end(); ++it) {
      if (it->procID == me)
        continue;
      MPI_Irecv(&(it->buffer[0]), it->buffer.size(), MPI_INT, it->procID,
          it->procID, comm, &it->reqID);
    }

    for (it = sendList->begin(); it != sendList->end(); ++it) {
      if (it->procID == me)
        continue;
      for (ID i = 0; i < it->vec.size(); i++)
        it->buffer[i] = field[fieldDim * it->vec[i] + iComp];

      MPI_Isend(&(it->buffer[0]), it->buffer.size(), MPI_INT, it->procID, me,
          comm, &it->reqID);
    }

    for (it = recvList->begin(); it != recvList->end(); ++it) {
      if (it->procID == me)
        continue;
      MPI_Wait(&it->reqID, MPI_STATUS_IGNORE);

      for (int i = 0; i < int(it->vec.size()); i++)
        field[fieldDim * it->vec[i] + iComp] = it->buffer[i];
    }

    for (it = sendList->begin(); it != sendList->end(); ++it) {
      if (it->procID == me)
        continue;
      MPI_Wait(&it->reqID, MPI_STATUS_IGNORE);
    }
  }
}

void allToAll(double* field, exchangeList_Type const * sendList,
    exchangeList_Type const * recvList, int fieldDim) {
  int me;
  MPI_Comm_rank(comm, &me);

  for (int iComp = 0; iComp < fieldDim; iComp++) {
    exchangeList_Type::const_iterator it;

    for (it = recvList->begin(); it != recvList->end(); ++it) {
      if (it->procID == me)
        continue;
      MPI_Irecv(&(it->doubleBuffer[0]), it->doubleBuffer.size(), MPI_DOUBLE,
          it->procID, it->procID, comm, &it->reqID);
    }

    for (it = sendList->begin(); it != sendList->end(); ++it) {
      if (it->procID == me)
        continue;
      for (ID i = 0; i < it->vec.size(); i++)
        it->doubleBuffer[i] = field[fieldDim * it->vec[i] + iComp];

      MPI_Isend(&(it->doubleBuffer[0]), it->doubleBuffer.size(), MPI_DOUBLE,
          it->procID, me, comm, &it->reqID);
    }

    for (it = recvList->begin(); it != recvList->end(); ++it) {
      if (it->procID == me)
        continue;
      MPI_Wait(&it->reqID, MPI_STATUS_IGNORE);

      for (int i = 0; i < int(it->vec.size()); i++)
        field[fieldDim * it->vec[i] + iComp] = it->doubleBuffer[i];
    }

    for (it = sendList->begin(); it != sendList->end(); ++it) {
      if (it->procID == me)
        continue;
      MPI_Wait(&it->reqID, MPI_STATUS_IGNORE);
    }
  }
}

int initialize_iceProblem(int nTriangles) {
  bool keep_proc = nTriangles > 0;

  createReducedMPI(keep_proc, reducedComm);

  isDomainEmpty = !keep_proc;

  // initialize ice problem pointer
  if (keep_proc) {
    std::cout << nTriangles
        << " elements of the triangular grid are stored on this processor"
        << std::endl;
  } else {
    std::cout
        << "No elements of the triangular grid are stored on this processor"
        << std::endl;
  }

  return 0;
}

//barycentric coordinates bcoords are properly updated only when functions return true.
bool belongToTria(double const* x, double const* t, double bcoords[3], double eps) {
  double v1[2],v2[2],v3[2];
  for(int i=0; i<2; ++i) {
  v1[i] = t[i + 2 * 0];
  v2[i] = t[i + 2 * 1];
  v3[i] = t[i + 2 * 2];
  }
  double det = (v3[1]-v2[1])*(v3[0]-v1[0]) - (v3[0]-v2[0])*(v3[1]-v1[1]);
  double c1,c2;

  bcoords[0] = ((v3[1]-v2[1])*(v3[0]-x[0]) - (v3[0]-v2[0])*(v3[1]-x[1]))/det;
  bcoords[1] = (-(v3[1]-v1[1])*(v3[0]-x[0]) + (v3[0]-v1[0])*(v3[1]-x[1]))/det;
  bcoords[2] = 1.0 - bcoords[0] - bcoords[1];

  return ( bcoords[0] > -eps) &&
         ( bcoords[1] > -eps) &&
         ( bcoords[2] > -eps );
}

  void procsSharingVertex(const int vertex, std::vector<int>& procIds) {
    int fCell = vertexToFCell[vertex];
    procIds.clear();
    int nEdg = nEdgesOnCells_F[fCell];
    int me;
    MPI_Comm_rank(comm, &me);
    for(int i=0; i<nEdg; ++i) {
      int fVertex = verticesOnCell_F[maxNEdgesOnCell_F * fCell + i]-1;
      if ((fVertex < nVertices_F) && (verticesMask_F[fVertex] & dynamic_ice_bit_value)) {
        int proc = trianglesProcIds[fVertex];
        if(proc != me)
          procIds.push_back(reduced_ranks[proc]);
      }
    }
  }

  void write_ascii_mesh(int const* indexToCellID_F,
    double const* bedTopography_F, double const* lowerSurface_F,
    double const* beta_F, double const* temperature_F,
    double const* surfaceAirTemperature_F, double const* basalHeatFlux_F,
    double const* stiffnessFactor_F,
    double const* effecPress_F, double const* muFriction_F,
    double const* bedRoughnessRC_F, double const* bulkFriction_F, double const* basalDebris_F,
    double const* thickness_F, double const* thicknessUncertainty_F,
    double const* smb_F, double const* smbUncertainty_F,
    double const* bmb_F, double const* bmbUncertainty_F,
    double const* observedSurfaceVelocityX_F, double const* observedSurfaceVelocityY_F,
    double const* observedSurfaceVelocityUncertainty_F, 
    double const* observedThicknessTendency_F, double const * observedThicknessTendencyUncertainty_F) {


    // Write out ASCII format

    std::cout << "Writing mesh to albany.msh." << std::endl;
    // msh file
    std::ofstream outfile;
    outfile.precision(15);
    std::stringstream name;
    int me;
    MPI_Comm_rank(comm, &me);
    name <<  "albany.msh." <<  me;
    outfile.open (name.str(), std::ios::out | std::ios::trunc);
    if (outfile.is_open()) {

      //creating set from vector so that we can find elements in the set in log time
      //boundary edges labels: 2 if ice margin, 1 otherwise
       std::vector<int> bdEdgesLabels(numBoundaryEdges,1);
       for (int i = 0; i < iceMarginEdgesLIds.size(); i++)
         bdEdgesLabels[iceMarginEdgesLIds[i]] = 2;

       std::vector<int> boundaryEdges; //list of edge vertices and edge label
       boundaryEdges.resize(3 * numBoundaryEdges);
       for (int index = 0; index < numBoundaryEdges; index++) {
         boundaryEdges[0 + 3 * index] = verticesOnEdge[0 + 2 * index];
         boundaryEdges[1 + 3 * index] = verticesOnEdge[1 + 2 * index];
         boundaryEdges[2 + 3 * index] = bdEdgesLabels[index];
       }

       outfile << "Format: " << 1 << "\n";  // first line stating the format (we are going to provide global ids)
       outfile << "Triangle " << 3 << "\n";  // second line saying it is a mesh of triangles
       outfile << nVertices << " " << nTriangles << " " << numBoundaryEdges << "\n";  // second line

       if(!std::is_sorted(indexToVertexID.begin(), indexToVertexID.end())) {
         std::cout << "ERROR: Global vertices IDs need to be sorted in the mesh" << std::endl;
         exit(1);
         //note, if not sorted, one has to sort the vertices before storing them in the mesh,
         //also, one has to reorder accordingly all the fields defined on vertices
         //(similarly to what is done for temperature, defined on triangles)
       }

       for (int index = 0; index < nVertices; index++) { //coordinates lines
          int iCell = vertexToFCell[index];
          //setting boundary vertices labels, 2 for dirichlet nodes, 1 otherwise
          bool isDirichletVertex = (dirichletCellsMask_F[(nLayers+1)*iCell] != 0) || isPinnedWallCell[iCell];
          int vertexLabel = (!isVertexBoundary[index]) ? 0 :
                            isDirichletVertex ? 3 : 1;

          outfile << indexToVertexID[index] << " " << xCell_F[iCell] / unit_length << " " << yCell_F[iCell] / unit_length << " " << vertexLabel << "\n"  ;
       }

       // sort triangle IDs (needed by Albany)
       std::vector<int> sortingIndex;
       computeSortingIndices(sortingIndex, indexToTriangleID, nTriangles);

       for (int iTria = 0; iTria < nTriangles; iTria++) {//triangles lines
         int index = sortingIndex[iTria];
         outfile << indexToTriangleID[index] << " " << verticesOnTria[0 + 3 * index] + 1 << " " << verticesOnTria[1 + 3 * index] + 1 << " " << verticesOnTria[2 + 3 * index] + 1 << " " << 1 << "\n"; // last digit can be used to specify a 'material'.  Not used by Albany LandIce, so giving dummy value
       }

       // sort edges IDs (needed by Albany)
       computeSortingIndices(sortingIndex, indexToEdgeID, numBoundaryEdges);

       for (int iEdge = 0; iEdge < numBoundaryEdges; iEdge++) { // boundary edges lines
         int index = sortingIndex[iEdge];
         outfile <<  indexToEdgeID[index] << " " << boundaryEdges[0 + 3 * index] + 1 << " " << boundaryEdges[1 + 3 * index] + 1 << " " << boundaryEdges[2 + 3 * index] << "\n"; //last digit can be used to tell whether it's floating or not.. but let's worry about this later.
       }

       outfile.close();
       }
    else {
       std::cout << "Failed to open mshfile!"<< std::endl;
    }

    // individual field values
    // Call needed functions to process MPAS fields to Albany units/format

    std::vector<std::pair<int, int> > marineBdyExtensionMap;  // local map to be created by importFields
    importFields(marineBdyExtensionMap, bedTopography_F, lowerSurface_F, thickness_F, beta_F,
                   stiffnessFactor_F, effecPress_F, muFriction_F, bedRoughnessRC_F, bulkFriction_F, basalDebris_F,
                   temperature_F, smb_F, minThickness);

    import2DFieldsObservations(marineBdyExtensionMap,
                    thicknessUncertainty_F,
                    smbUncertainty_F,
                    bmb_F, bmbUncertainty_F,
                    observedSurfaceVelocityX_F, observedSurfaceVelocityY_F, observedSurfaceVelocityUncertainty_F,
                    observedThicknessTendency_F, observedThicknessTendencyUncertainty_F,
                    surfaceAirTemperature_F, basalHeatFlux_F,
                    indexToCellID_F);

    // apparent mass balance
    std::vector<double> appMbData(smbData.size()),
                        appMbUncertaintyData(smbData.size()),
                        muLogData(muFrictionData.size()),
                        stiffnessLogData(stiffnessFactorData.size());

    for (int i=0; i<smbData.size(); ++i) {
      appMbData[i] = smbData[i]+bmbData[i]- observedDHDtData[i];
      //assuming fields are uncorrelated
      double variance = std::pow(smbUncertaintyData[i],2)+std::pow(bmbUncertaintyData[i],2)+std::pow(observedDHDtUncertaintyData[i],2);
      appMbUncertaintyData[i] =std::sqrt(variance);
    }

    //Min value for mu friction and stiffness factor to avoid NAN when taking the log
    double minValue = 1e-8;    
    for (int i=0; i<muFrictionData.size(); ++i)
      muLogData[i] = std::log(std::max(muFrictionData[i],minValue));
    for (int i=0; i<stiffnessFactorData.size(); ++i)
      stiffnessLogData[i] = std::log(std::max(stiffnessFactorData[i],minValue));

    // Write out individual fields
    write_ascii_mesh_field_int(indexToCellIDData, "mpas_cellID");
    write_ascii_mesh_field(thicknessData, "thickness");
    write_ascii_mesh_field(thicknessUncertaintyData, "thickness_uncertainty");

    write_ascii_mesh_field(elevationData, "surface_height");
    write_ascii_mesh_field(bedTopographyData, "bed_topography");

    write_ascii_mesh_field(surfaceAirTemperatureData, "surface_air_temperature");
    write_ascii_mesh_field(basalHeatFluxData, "basal_heat_flux");

    write_ascii_mesh_field(betaData, "beta");
    write_ascii_mesh_field(muFrictionData, "mu");
    write_ascii_mesh_field(muLogData, "mu_log");
    write_ascii_mesh_field(bedRoughnessData, "bed_roughness");
    
    write_ascii_mesh_field(stiffnessFactorData, "stiffening_factor");
    write_ascii_mesh_field(stiffnessLogData, "stiffening_factor_log");

    write_ascii_mesh_field(smbData, "surface_mass_balance");
    write_ascii_mesh_field(smbUncertaintyData, "surface_mass_balance_uncertainty");

    write_ascii_mesh_field(bmbData, "basal_mass_balance");
    write_ascii_mesh_field(bmbUncertaintyData, "basal_mass_balance_uncertainty");
    
    write_ascii_mesh_field(observedDHDtData, "dhdt");
    write_ascii_mesh_field(observedDHDtUncertaintyData, "dhdt_uncertainty");
    
    write_ascii_mesh_field(appMbData, "apparent_mass_balance");
    write_ascii_mesh_field(appMbUncertaintyData, "apparent_mass_balance_uncertainty");
    
    write_ascii_mesh_field(observedVeloUncertaintyData, "surface_velocity_uncertainty");

    write_ascii_mesh_field(effecPressData, "effective_pressure");


    // These two fields are more complicated than the others so cannot use the function to write out

    std::cout << "Writing temperature.ascii." << std::endl;
    outfile.open ("temperature.ascii", std::ios::out | std::ios::trunc);
    if (outfile.is_open()) {
      outfile << nTriangles << " " << nLayers << "\n";  //number of triangles and number of layers on first line

      double midLayer = 0;
      for (int il = 0; il < nLayers; il++) { //sigma coordinates for temperature
        midLayer += layersRatio[il]/2.0;
        outfile << midLayer << "\n";
        midLayer += layersRatio[il]/2.0;
      }

      // sort triangle IDs (needed by Albany)
      std::vector<int> sortingIndex;
      computeSortingIndices(sortingIndex,indexToTriangleID,nTriangles);

      int lElemColumnShift = (Ordering == 1) ? 1 : nTriangles;
      int elemLayerShift = (Ordering == 0) ? 1 : nLayers;
      for(int il = 0; il<nLayers; ++il)
        for(int i = 0; i<nTriangles; ++i)  {//temperature values layer by layer
          int index = sortingIndex[i];
          outfile << temperatureDataOnPrisms[index*elemLayerShift + il*lElemColumnShift]<<"\n";
        }

      outfile.close();
    }
    else {
       std::cout << "Failed to open temperature ascii file!"<< std::endl;
    }

    std::cout << "Writing surface_velocity.ascii." << std::endl;
    outfile.open ("surface_velocity.ascii", std::ios::out | std::ios::trunc);
    if (outfile.is_open()) {
       outfile << nVertices << " " << 2 << "\n";  //number of vertices, number of components per vertex
       for(int i = 0; i<nVertices; ++i)
         outfile << observedVeloXData[i] << "\n";
       for(int i = 0; i<nVertices; ++i)
         outfile << observedVeloYData[i] << "\n";
       outfile.close();
    }
    else {
       std::cout << "Failed to open surface velocity ascii file!"<< std::endl;
    }

    //here we save the surface velocity as an extruded field,
    //having two levels at sigma coords 0 and 1
    //this enables Albany to prescribe surface velocity as Dirichlet BC.
    //Pinned land walls (config_fem_land_wall_velocity = 'zero') are Dirichlet
    //vertices too (label 3), but their prescribed velocity is zero, as in the
    //forward solve, not the observations, so write zero there.  The
    //observations are kept in surface_velocity.ascii.
    std::cout << "Writing extruded_surface_velocity.ascii." << std::endl;
    outfile.open ("extruded_surface_velocity.ascii", std::ios::out | std::ios::trunc);
    if (outfile.is_open()) {
       outfile << nVertices << " " << 2 << " " << 2 << "\n";  //number of vertices, number of levels, number of components per vertex
       outfile << 0.0 << "\n";
       outfile << 1.0 << "\n";  // sigma coordinates for velocity
       for(int il=0; il<2; ++il) {
         for(int i = 0; i<nVertices; ++i)
           outfile << (isPinnedWallVertex(i) ? 0.0 : observedVeloXData[i]) << "\n";
         for(int i = 0; i<nVertices; ++i)
           outfile << (isPinnedWallVertex(i) ? 0.0 : observedVeloYData[i]) << "\n";
       }
       outfile.close();
    }
    else {
       std::cout << "Failed to open surface velocity ascii file!"<< std::endl;
    }


    std::cout << "\nWriting of all Albany fields complete." << std::endl;

  }


  // compute sortingIndices, so that vectorToSort[sortingIndices[i]], i=0, 1, ..., numIndices-1 is sorted
  void computeSortingIndices(std::vector<int>& sortingIndices, const std::vector<int>& vectorToSort, int numIndices) {
    // sort triangle IDs (needed by Albany)
    sortingIndices.resize(numIndices);

    // sortingIndices = [0,1,2,..,nTriangles-1];
    for (int i = 0; i < numIndices; i++)
      sortingIndices[i] = i;

    //compute sortingIndices that makes indexToTriangleID sorted
    std::sort(sortingIndices.begin(), sortingIndices.end(), [&](int il, int ir) {
            return (vectorToSort[il] < vectorToSort[ir]);
        });
  }


  void write_ascii_mesh_field(std::vector<double> fieldData, std::string filenamebase) {

    std::string filename = filenamebase+".ascii";
    std::cout << "Writing " << filename << std::endl;
    std::ofstream outfile;
    outfile.precision(15);
    outfile.open (filename.c_str(), std::ios::out | std::ios::trunc);
    if (outfile.is_open()) {
       outfile << nVertices << "\n";  //number of vertices on first line
       for(int i = 0; i < nVertices; ++i)
         outfile << fieldData[i] << "\n";
       outfile.close();
    }
    else {
       std::cout << "Error: Failed to open  "+filename << std::endl;
    }
  }


  void write_ascii_mesh_field_int(std::vector<int> fieldData, std::string filenamebase) {

    std::string filename = filenamebase+".ascii";
    std::cout << "Writing " << filename << std::endl;
    std::ofstream outfile;
    outfile.open (filename.c_str(), std::ios::out | std::ios::trunc);
    if (outfile.is_open()) {
       outfile << nVertices << "\n";  //number of vertices on first line
       for(int i = 0; i < nVertices; ++i)
         outfile << fieldData[i] << "\n";
       outfile.close();
    }
    else {
       std::cout << "Error: Failed to open  "+filename << std::endl;
    }
  }

