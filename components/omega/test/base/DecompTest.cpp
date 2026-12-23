//===-- Test driver for OMEGA Decomp -----------------------------*- C++ -*-===/
//
/// \file
/// \brief Test driver for OMEGA domain decomposition (Decomp)
///
/// This driver tests the OMEGA domain decomposition, decomposing the
/// horizontal domain and creating a number of index-space arrays for
/// locating and describing mesh locations within a parallel distributed
/// memory.
///
//
//===-----------------------------------------------------------------------===/

#include "Decomp.h"
#include "Config.h"
#include "DataTypes.h"
#include "Error.h"
#include "IO.h"
#include "Logging.h"
#include "MachEnv.h"
#include "Pacer.h"
#include "Reductions.h"
#include "mpi.h"

#include <iostream>
#include <utility>
#include <vector>

using namespace OMEGA;

//------------------------------------------------------------------------------
// The initialization routine for Decomp testing. It calls various
// init routines, including the creation of the default decomposition.

void initDecompTest() {

   // Initialize the Machine Environment class - this also creates
   // the default MachEnv. Then retrieve the default environment and
   // some needed data members.
   MachEnv::init(MPI_COMM_WORLD);
   MachEnv *DefEnv  = MachEnv::getDefault();
   MPI_Comm DefComm = DefEnv->getComm();

   initLogging(DefEnv);
   LOG_INFO("---- Starting Decomp unit tests ----");

   // Open config file
   Config("Omega");
   Config::readAll("omega.yml");

   // Initialize the IO system
   IO::init(DefComm);

   // Create the default decomposition (initializes the decomposition)
   Decomp::init();

   return;
}

void testDecomp(Decomp *TestDecomp) {
   // Get MPI vars if needed
   MachEnv *DefEnv = MachEnv::getDefault();
   MPI_Comm Comm   = DefEnv->getComm();
   I4 MyTask       = DefEnv->getMyTask();
   I4 NumTasks     = DefEnv->getNumTasks();
   bool IsMaster   = DefEnv->isMasterTask();

   // Extract some index info from Decomp
   I4 NCellsGlobal    = TestDecomp->NCellsGlobal;
   I4 NCellsOwned     = TestDecomp->NCellsOwned;
   I4 NEdgesGlobal    = TestDecomp->NEdgesGlobal;
   I4 NEdgesOwned     = TestDecomp->NEdgesOwned;
   I4 NEdgesAll       = TestDecomp->NEdgesAll;
   I4 NVerticesGlobal = TestDecomp->NVerticesGlobal;
   I4 NVerticesOwned  = TestDecomp->NVerticesOwned;

   // Test that all Cells, Edges, Vertices are accounted for by
   // summing the list of owned values by all tasks. The result should
   // be the sum of the integers from 1 to NCellsGlobal (or edges, vertices).
   I4 RefSumCells    = 0;
   I4 RefSumEdges    = 0;
   I4 RefSumVertices = 0;
   for (int n = 0; n < NCellsGlobal; ++n)
      RefSumCells += n + 1;
   for (int n = 0; n < NEdgesGlobal; ++n)
      RefSumEdges += n + 1;
   for (int n = 0; n < NVerticesGlobal; ++n)
      RefSumVertices += n + 1;
   I4 LocSumCells          = 0;
   I4 LocSumEdges          = 0;
   I4 LocSumVertices       = 0;
   HostArray1DI4 CellIDH   = TestDecomp->CellIDH;
   HostArray1DI4 EdgeIDH   = TestDecomp->EdgeIDH;
   HostArray1DI4 VertexIDH = TestDecomp->VertexIDH;
   for (int n = 0; n < NCellsOwned; ++n)
      LocSumCells += CellIDH(n);
   for (int n = 0; n < NEdgesOwned; ++n)
      LocSumEdges += EdgeIDH(n);
   for (int n = 0; n < NVerticesOwned; ++n)
      LocSumVertices += VertexIDH(n);
   I4 SumCells    = globalSum(LocSumCells, Comm);
   I4 SumEdges    = globalSum(LocSumEdges, Comm);
   I4 SumVertices = globalSum(LocSumVertices, Comm);

   if (SumCells != RefSumCells)
      ABORT_ERROR("DecompTest: Sum cell ID test FAIL {} {}", SumCells,
                  RefSumCells);
   if (SumEdges != RefSumEdges)
      ABORT_ERROR("DecompTest: Sum edge ID test FAIL {} {}", SumEdges,
                  RefSumEdges);
   if (SumVertices != RefSumVertices)
      ABORT_ERROR("DecompTest: Sum vertex ID test FAIL {} {}", SumVertices,
                  RefSumVertices);

   // Test the vector-reconstruction stencil arrays (spherical meshes
   // only): each owned cell's count is in range, active entries are
   // resolvable local edges, and padding columns carry the NEdgesAll
   // sentinel (confirms no compaction, so columns stay aligned with
   // ReconWeightsCell).
   if (TestDecomp->OnSphere) {
      I4 MaxEdges2                     = TestDecomp->MaxEdges2;
      HostArray1DI4 NEdgesReconOnCellH = TestDecomp->NEdgesReconOnCellH;
      HostArray2DI4 ReconStencilCellH  = TestDecomp->ReconStencilCellH;
      I4 LocalReconErrors              = 0;
      for (int Cell = 0; Cell < NCellsOwned; ++Cell) {
         I4 NStencil = NEdgesReconOnCellH(Cell);
         if (NStencil <= 0 || NStencil > MaxEdges2)
            ++LocalReconErrors;
         for (int J = 0; J < MaxEdges2; ++J) {
            I4 StencilEdge = ReconStencilCellH(Cell, J);
            if (J < NStencil) {
               if (StencilEdge < 0 || StencilEdge >= NEdgesAll)
                  ++LocalReconErrors;
            } else if (StencilEdge != NEdgesAll) {
               ++LocalReconErrors;
            }
         }
      }
      I4 ReconErrors = globalSum(LocalReconErrors, Comm);
      if (ReconErrors != 0)
         ABORT_ERROR("DecompTest: ReconStencilCell consistency "
                     "test FAIL {}",
                     ReconErrors);
   }
}

//------------------------------------------------------------------------------
// Tests the initial linear distribution used to read the mesh, for sizes
// and task counts that do not depend on the test mesh or the number of tasks
// this test runs on. Every index must be on exactly one task, in order, with
// no task given an index past the end and none left empty when there are at
// least as many indices as tasks (as ParMETIS requires). Returns the number
// of failures.

int testLinearDistrib() {

   // {NGlobal, NumTasks}, including layouts where giving every task but the
   // last a full block of ceil(NGlobal/NumTasks) would leave the last task
   // a negative count
   std::vector<std::pair<I4, I4>> Cases = {
       {465044, 1024}, {3693225, 12800}, {1794, 64}, {7153, 8},
       {16, 8},        {7, 8},           {1, 1},     {5, 1}};

   int NFail = 0;
   for (const auto &[NGlobal, NumTasks] : Cases) {
      LinearDistrib Distrib(NGlobal, NumTasks);
      I4 Next = 0; // expected start of the next task's block
      for (int Task = 0; Task < NumTasks; ++Task) {
         I4 Start = Distrib.start(Task);
         I4 Size  = Distrib.size(Task);
         bool Bad = Start != Next || Size < 0 || Size > Distrib.MaxSize ||
                    (NGlobal >= NumTasks && Size == 0);
         for (int I = 0; I < Size && !Bad; ++I)
            Bad = Distrib.task(Start + I) != Task;
         if (Bad) {
            LOG_ERROR("DecompTest: LinearDistrib FAIL for {} over {} tasks "
                      "on task {}: start {} (expected {}), size {}",
                      NGlobal, NumTasks, Task, Start, Next, Size);
            ++NFail;
            break;
         }
         Next = Start + Size;
      }
      if (Next != NGlobal) {
         LOG_ERROR("DecompTest: LinearDistrib FAIL for {} over {} tasks: "
                   "{} entries distributed",
                   NGlobal, NumTasks, Next);
         ++NFail;
      }
   }
   return NFail;
}

//------------------------------------------------------------------------------
// The test driver for Decomp. This tests the decomposition of a sample
// horizontal domain and verifies the mesh is decomposed correctly.
//
int main(int argc, char *argv[]) {

   // Initialize the global MPI environment
   MPI_Init(&argc, &argv);
   Kokkos::initialize();
   Pacer::initialize(MPI_COMM_WORLD);
   Pacer::setPrefix("Omega:");
   {
      // Call initialization routine to create the default decomposition
      initDecompTest();

      // Test retrieval of the default decomposition
      Decomp *DefDecomp = Decomp::getDefault();

      // Test the initial linear distribution used to read the mesh
      if (testLinearDistrib() != 0)
         ABORT_ERROR("DecompTest: LinearDistrib test FAIL");

      // Test the default decomposition
      testDecomp(DefDecomp);

      MachEnv *DefEnv = MachEnv::getDefault();

      // Test creation of custom decomposition
      Decomp *AnotherDecomp = Decomp::create(
          "AnotherDecomp", DefEnv, (DefEnv->getNumTasks() + 1) / 2,
          PartitioningMethod::MetisKWay, ReorderingMethod::None, 4,
          "OmegaMesh.nc");

      OMEGA_REQUIRE(Decomp::get("AnotherDecomp"),
                    "DecompTest: another decomp create FAIL")

      // Test another decomp
      testDecomp(AnotherDecomp);

      // Clean up
      Decomp::clear();
      MachEnv::removeAll();

      LOG_INFO("---- DecompTest: Successful completion ----");
   }
   Pacer::finalize();
   Kokkos::finalize();
   MPI_Barrier(MPI_COMM_WORLD);
   MPI_Finalize();

   // if we made it to the end, return success
   return 0;

} // end of main
//===-----------------------------------------------------------------------===/
