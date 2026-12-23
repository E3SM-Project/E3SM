#ifndef OMEGA_HORZOPERATORS_H
#define OMEGA_HORZOPERATORS_H

#include "DataTypes.h"
#include "GlobalConstants.h"
#include "HorzMesh.h"
#include "HorzUtil.h"
#include "MathUtils.h"
#include "VertCoord.h"

namespace OMEGA {

class DivergenceOnCell {
 public:
   DivergenceOnCell(HorzMesh const *Mesh, VertCoord const *VCoord);

   KOKKOS_FUNCTION void operator()(const TeamMember &Team,
                                   const Array2DReal &DivCell, int ICell,
                                   const Array2DReal &VecEdge) const {
      const int KMin         = MinLayerCell(ICell);
      const int KMax         = MaxLayerCell(ICell);
      const Real InvAreaCell = 1._Real / AreaCell(ICell);

      parallelForInner(
          Team, Range{KMin, KMax}, INNER_LAMBDA(int K) {
             Real DivCellTmp = 0;
             for (int J = 0; J < NEdgesOnCell(ICell); ++J) {
                const int JEdge = EdgesOnCell(ICell, J);
                if (K < MinLayerEdgeTop(JEdge) || K > MaxLayerEdgeBot(JEdge))
                   continue;
                DivCellTmp -= DvEdge(JEdge) * EdgeSignOnCell(ICell, J) *
                              VecEdge(JEdge, K) * InvAreaCell;
             }
             DivCell(ICell, K) = DivCellTmp;
          });
   }

 private:
   Array1DI4 NEdgesOnCell;
   Array2DI4 EdgesOnCell;
   Array1DReal DvEdge;
   Array1DReal AreaCell;
   Array2DReal EdgeSignOnCell;
   Array1DI4 MinLayerCell;
   Array1DI4 MaxLayerCell;
   Array1DI4 MinLayerEdgeTop;
   Array1DI4 MaxLayerEdgeBot;
};

class GradientOnEdge {
 public:
   GradientOnEdge(HorzMesh const *Mesh, VertCoord const *VCoord);

   KOKKOS_FUNCTION void operator()(const TeamMember &Team,
                                   const Array2DReal &GradEdge, int IEdge,
                                   const Array2DReal &ScalarCell) const {
      const int KMin       = MinLayerEdgeBot(IEdge);
      const int KMax       = MaxLayerEdgeTop(IEdge);
      const Real InvDcEdge = 1._Real / DcEdge(IEdge);
      const auto JCell0    = CellsOnEdge(IEdge, 0);
      const auto JCell1    = CellsOnEdge(IEdge, 1);

      parallelForInner(
          Team, Range{KMin, KMax}, INNER_LAMBDA(int K) {
             GradEdge(IEdge, K) =
                 InvDcEdge * (ScalarCell(JCell1, K) - ScalarCell(JCell0, K));
          });
   }

 private:
   Array2DI4 CellsOnEdge;
   Array1DReal DcEdge;
   Array1DI4 MinLayerEdgeBot;
   Array1DI4 MaxLayerEdgeTop;
};

class CurlOnVertex {
 public:
   CurlOnVertex(HorzMesh const *Mesh, VertCoord const *VCoord);

   KOKKOS_FUNCTION void operator()(const TeamMember &Team,
                                   const Array2DReal &CurlVertex, int IVertex,
                                   const Array2DReal &VecEdge) const {
      const int KMin             = MinLayerVertexTop(IVertex);
      const int KMax             = MaxLayerVertexBot(IVertex);
      const Real InvAreaTriangle = 1._Real / AreaTriangle(IVertex);

      parallelForInner(
          Team, Range{KMin, KMax}, INNER_LAMBDA(int K) {
             Real CurlVertexTmp = 0;
             for (int J = 0; J < VertexDegree; ++J) {
                const int JEdge = EdgesOnVertex(IVertex, J);
                if (K < MinLayerEdgeTop(JEdge) || K > MaxLayerEdgeBot(JEdge))
                   continue;
                CurlVertexTmp += DcEdge(JEdge) * EdgeSignOnVertex(IVertex, J) *
                                 VecEdge(JEdge, K) * InvAreaTriangle;
             }
             CurlVertex(IVertex, K) = CurlVertexTmp;
          });
   }

 private:
   I4 VertexDegree;
   Array2DI4 EdgesOnVertex;
   Array1DReal DcEdge;
   Array1DReal AreaTriangle;
   Array2DReal EdgeSignOnVertex;
   Array1DI4 MinLayerVertexTop;
   Array1DI4 MaxLayerVertexBot;
   Array1DI4 MinLayerEdgeTop;
   Array1DI4 MaxLayerEdgeBot;
};

class TangentialReconOnEdge {
 public:
   TangentialReconOnEdge(HorzMesh const *Mesh, VertCoord const *VCoord);

   KOKKOS_FUNCTION void operator()(const TeamMember &Team,
                                   const Array2DReal &ReconEdge, int IEdge,
                                   const Array2DReal &VecEdge) const {
      const int KMin = MinLayerEdgeBot(IEdge);
      const int KMax = MaxLayerEdgeTop(IEdge);

      parallelForInner(
          Team, Range{KMin, KMax}, INNER_LAMBDA(int K) {
             Real ReconEdgeTmp = 0;
             for (int J = 0; J < NEdgesOnEdge(IEdge); ++J) {
                const int JEdge = EdgesOnEdge(IEdge, J);
                if (K < MinLayerEdgeTop(JEdge) || K > MaxLayerEdgeBot(JEdge))
                   continue;
                ReconEdgeTmp += WeightsOnEdge(IEdge, J) * VecEdge(JEdge, K);
             }
             ReconEdge(IEdge, K) = ReconEdgeTmp;
          });
   }

 private:
   Array1DI4 NEdgesOnEdge;
   Array2DI4 EdgesOnEdge;
   Array2DReal WeightsOnEdge;
   Array1DI4 MinLayerEdgeBot;
   Array1DI4 MaxLayerEdgeTop;
   Array1DI4 MinLayerEdgeTop;
   Array1DI4 MaxLayerEdgeBot;
};

enum class InterpCellToEdgeOption { Anisotropic, Isotropic };

class InterpCellToEdge {
 public:
   InterpCellToEdge(const HorzMesh *Mesh);

   KOKKOS_FUNCTION Real operator()(int IEdge, const Array1DReal &ArrayCell,
                                   InterpCellToEdgeOption Option) const {
      switch (Option) {
      case InterpCellToEdgeOption::Anisotropic:
         return interpolateAnisotropic(IEdge, ArrayCell);
      case InterpCellToEdgeOption::Isotropic:
         return interpolateIsotropic(IEdge, ArrayCell);
      default:
         return interpolateIsotropic(IEdge, ArrayCell);
      }
   };

 private:
   KOKKOS_FUNCTION Real
   interpolateAnisotropic(int IEdge, const Array1DReal &ArrayCell) const {
      const int JCell0 = CellsOnEdge(IEdge, 0);
      const int JCell1 = CellsOnEdge(IEdge, 1);

      return 0.5_Real * (ArrayCell(JCell0) + ArrayCell(JCell1));
   };

   KOKKOS_FUNCTION Real
   interpolateIsotropic(int IEdge, const Array1DReal &ArrayCell) const {

      Real Accum     = 0;
      Real AreaAccum = 0;
      for (int J = 0; J < 2; ++J) {
         const int JVertex = VerticesOnEdge(IEdge, J);
         for (int L = 0; L < VertexDegree; ++L) {
            const Real KiteArea = KiteAreasOnVertex(JVertex, L);
            const int LCell     = CellsOnVertex(JVertex, L);

            Accum += ArrayCell(LCell) * KiteArea;
            AreaAccum += KiteArea;
         }
      }

      const Real InvAreaAccum = 1._Real / AreaAccum;
      return Accum * InvAreaAccum;
   };

   Array2DI4 CellsOnEdge;
   Array2DI4 VerticesOnEdge;
   Array2DI4 CellsOnVertex;
   Array2DReal KiteAreasOnVertex;
   I4 VertexDegree;
};

class SecondDerivativeOnCell {
   /*
      \brief deriv two computation
      \author Doug Jacobsen, Bill Skamarock
      \date   03/09/12
      \details
       This routine precomputes the second derivative values for tracer
       advection. It computes cell coefficients for the polynomial fit
       as described in:
       Skamarock, W. C., & Gassmann, A. (2011).
         Conservative Transport Schemes for Spherical Geodesic Meshs:
         High-Order Flux Operators for ODE-Based Time Integration.
         Monthly Weather Review, 139(9), 2962-2975.
         doi:10.1175/MWR-D-10-05056.1
       This is performed during model initialization.
   */
 public:
   SecondDerivativeOnCell(HorzMesh const *Mesh);
   KOKKOS_FUNCTION ~SecondDerivativeOnCell() {}
   KOKKOS_FUNCTION void operator()(const Array3DReal &DerivTwo,
                                   const int ICell) const {
      const int NEdges = NEdgesOnCell(ICell);

      // check to see if we are reaching outside the halo
      auto CellList = Kokkos::subview(CellListCell, ICell, Kokkos::ALL);
      bool doCell   = true;
      CellList[0]   = ICell;
      for (int J = 1; J <= NEdges; ++J)
         CellList[J] = CellsOnCell(ICell, J - 1);

      for (int I = 0; I <= NEdges; ++I)
         if (NCellsAll <= CellList[I])
            doCell = false;
      if (!doCell)
         return;

      auto XP      = Kokkos::subview(XPCell, ICell, Kokkos::ALL);
      auto YP      = Kokkos::subview(YPCell, ICell, Kokkos::ALL);
      auto Angle2D = Kokkos::subview(Angle2DCell, ICell, Kokkos::ALL);
      auto B       = Kokkos::subview(BCell, ICell, Kokkos::ALL, Kokkos::ALL);
      if (OnSphere) {
         const Array1DI4 edgesOnCell =
             Kokkos::subview(EdgesOnCell, ICell, Kokkos::ALL);
         DetermineSphericalPatchGeometry(
             NEdges, edgesOnCell, VerticesOnEdge, XCell, YCell, ZCell, XVertex,
             YVertex, ZVertex, CellList, XP, YP, Angle2D, ThetaAbs[ICell]);
      } else { // On an x-y plane
         const Array1DI4 edgesOnCell =
             Kokkos::subview(EdgesOnCell, ICell, Kokkos::ALL);
         DeterminePlanerPatchGeometry(ICell, NEdges, edgesOnCell, CellsOnEdge,
                                      AngleEdge, DcEdge, XP, YP, Angle2D);
      }
      LeastSquaresFit(XP, YP, NEdges, B);

      // fill second derivative stencil for rk advection
      for (int I = 0; I < NEdges; ++I) {
         const I4 IEdge   = EdgesOnCell(ICell, I);
         const I4 Ind     = (ICell == CellsOnEdge(IEdge, 0)) ? 0 : 1;
         const Real Theta = Angle2D[I];
         const Real x     = Math::cos(Theta);
         const Real y     = Math::sin(Theta);
         const Real xx    = Math::pow<2>(x);
         const Real xy    = x * y;
         const Real yy    = Math::pow<2>(y);
         // Real(2) rather than 2._Real: nvcc 12.9 on pm-gpu fails to find
         // the _Real literal operator here
         for (int J = 0; J <= NEdges; ++J)
            DerivTwo(J, Ind, IEdge) = Real(2) * xx * B(3, J) +
                                      Real(2) * xy * B(4, J) +
                                      Real(2) * yy * B(5, J);
      }
   }

 private:
   // MaxMaxEdges is used to dimention arrays that include ICell and the
   // neighbor cells, so it is technically one more than MaxEdges.
   static constexpr I4 MaxMaxEdges = HorzMesh::MaxEdgesBound + 1;
   static constexpr R8 Pii         = 3.141592653589793_Real;
   static constexpr Real MinNorm   = std::numeric_limits<Real>::min();

   const bool OnSphere;
   const I4 NCellsAll;
   const I4 MaxEdges;
   Array1DI4 NEdgesOnCell;
   Array2DI4 EdgesOnCell;
   Array2DI4 CellsOnCell;
   Array2DI4 CellsOnEdge;
   Array2DI4 VerticesOnEdge;

   Array1DReal XCell;
   Array1DReal YCell;
   Array1DReal ZCell;
   Array1DReal DvEdge;
   Array1DReal DcEdge;
   Array1DReal AngleEdge;
   Array1DReal AreaCell;
   Array2DReal EdgeSignOnCell;
   Array1DReal XVertex;
   Array1DReal YVertex;
   Array1DReal ZVertex;

   Array1DReal ThetaAbs;
   Array2DReal XPCell;
   Array2DReal YPCell;
   Array2DReal Angle2DCell;
   Array3DReal BCell;
   Array2DI4 CellListCell;

 protected:
   KOKKOS_INLINE_FUNCTION static void LeastSquaresFit(const Array1DReal XP,
                                                      const Array1DReal YP,
                                                      const int NEdges,
                                                      Array2DReal B) {
      constexpr int NA        = 6;
      Real P[MaxMaxEdges][NA] = {};

      // (polynomial_order == 2) is the only order supported
      // The first row is for the origin (0,0) since the data
      // is relative to the ICell centroid.
      P[0][0] = 1._Real;
      for (int I = 1; I <= NEdges; ++I) {
         P[I][0] = 1._Real;
         P[I][1] = XP[I - 1];
         P[I][2] = YP[I - 1];
         P[I][3] = XP[I - 1] * XP[I - 1];
         P[I][4] = XP[I - 1] * YP[I - 1];
         P[I][5] = YP[I - 1] * YP[I - 1];
      }
      poly_fit_2<NA>(P, B, 1 + NEdges);
   }

   KOKKOS_INLINE_FUNCTION static void DeterminePlanerPatchGeometry(
       const int ICell, const int NEdges, const Array1DI4 EdgesOnCell,
       const Array2DI4 CellsOnEdge, const Array1DReal AngleEdge,
       const Array1DReal DcEdge, Array1DReal XP, Array1DReal YP,
       Array1DReal Angle2D) {
      for (int I = 0; I < NEdges; ++I) {
         const auto IEdge = EdgesOnCell[I];
         Angle2D[I]       = AngleEdge(IEdge);
         if (ICell != CellsOnEdge(IEdge, 0))
            Angle2D[I] -= Pii;
         XP[I] = DcEdge(IEdge) * Math::cos(Angle2D[I]);
         YP[I] = DcEdge(IEdge) * Math::sin(Angle2D[I]);
      }
   }
   KOKKOS_INLINE_FUNCTION static void DetermineSphericalPatchGeometry(
       const int NEdges, const Array1DI4 EdgesOnCell,
       const Array2DI4 VerticesOnEdge, const Array1DReal XCell,
       const Array1DReal YCell, const Array1DReal ZCell,
       const Array1DReal XVertex, const Array1DReal YVertex,
       const Array1DReal ZVertex, const Array1DI4 CellList, Array1DReal XP,
       Array1DReal YP, Array1DReal Angle2D, Real &ThetaAbs) {
      const Real length_scale = 1._Real;
      // the mesh is required to lie on the sphere of radius REarth
      const Real sphereRadius = REarth;
      Real XC[MaxMaxEdges]    = {};
      Real YC[MaxMaxEdges]    = {};
      Real ZC[MaxMaxEdges]    = {};

      Real Thetat_prev = 0;
      Real Thetav_prev = 0;

      for (int I = 0; I <= NEdges; ++I) {
         const auto J = CellList[I];
         XC[I]        = XCell(J) / sphereRadius;
         YC[I]        = YCell(J) / sphereRadius;
         ZC[I]        = ZCell(J) / sphereRadius;
      }
      // TODO: Switch to Math::isApprox (E3SM-Project/Omega#761)
      if (ZC[0] == 1.0_Real ||
          (Kokkos::abs(XC[0]) < MinNorm && Kokkos::abs(YC[0]) < MinNorm))
         ThetaAbs = Pii / 2._Real;
      else if (1 - ZC[0] < 1.0e-6)
         ThetaAbs = Pii / 2._Real - (1 - ZC[0]) * Math::atan2(YC[0], XC[0]);
      else
         ThetaAbs =
             Pii / 2._Real - sphere_angle(XC[0], YC[0], ZC[0], XC[1], YC[1],
                                          ZC[1], 0._Real, 0._Real, 1._Real);

      for (int I = 0; I < NEdges; ++I) {
         int Ip1 = I + 1, Ip2 = I + 2;
         if (NEdges < Ip2)
            Ip2 = 1;
         // angles from cell center to neighbor centers (thetav)
         const Real Thetav = sphere_angle(XC[0], YC[0], ZC[0], XC[Ip1], YC[Ip1],
                                          ZC[Ip1], XC[Ip2], YC[Ip2], ZC[Ip2]);
         Real Dl_sphere = sphereRadius * arc_length(XC[0], YC[0], ZC[0],
                                                    XC[Ip1], YC[Ip1], ZC[Ip1]);

         Dl_sphere /= length_scale;
         // Thetat = 0.  this defines the x direction,
         // cell center 0 -> this defines the x direction, longitude line
         const Real Thetat = I ? Thetat_prev + Thetav_prev : ThetaAbs;
         Thetat_prev       = Thetat;
         Thetav_prev       = Thetav;

         XP[I] = Math::cos(Thetat) * Dl_sphere;
         YP[I] = Math::sin(Thetat) * Dl_sphere;

         const I4 IEdge = EdgesOnCell[I];
         Real XV[2] = {}, YV[2] = {}, ZV[2] = {}, EC[3] = {};
         for (int J = 0; J < 2; ++J) {
            const I4 vert = VerticesOnEdge(IEdge, J);
            XV[J]         = XVertex(vert) / sphereRadius;
            YV[J]         = YVertex(vert) / sphereRadius;
            ZV[J]         = ZVertex(vert) / sphereRadius;
         }
         arc_bisect(XV[0], YV[0], ZV[0], XV[1], YV[1], ZV[1], EC[0], EC[1],
                    EC[2]);
         Real ThTmp = sphere_angle(XC[0], YC[0], ZC[0], XC[Ip1], YC[Ip1],
                                   ZC[Ip1], EC[0], EC[1], EC[2]);
         ThTmp += Thetat;
         Angle2D[I] = ThTmp;
      }
   }
};

class MasksAndCoefficients {

   KOKKOS_INLINE_FUNCTION static void swap(Array2DI4 &vec, const int m,
                                           const int n) {
      for (int i : {0, 1}) {
         const I4 j = vec(i, m);
         vec(i, m)  = vec(i, n);
         vec(i, n)  = j;
      }
   }
   // Sort the second dimension (values) of vec based on the first (keys):
   // Array1DI4 keys   = Kokkos::subview(vec, 0, Kokkos::ALL);
   // Array1DI4 values = Kokkos::subview(vec, 1, Kokkos::ALL);
   // Use iterative insertion sort to keep this SYCL-device compatible
   // (recursive device calls are rejected by DPC++).
   KOKKOS_INLINE_FUNCTION static void sort_by_key(Array2DI4 &vec, const I4 low,
                                                  const I4 high) {
      if (low > high) {
         Kokkos::abort("MasksAndCoefficients::sort_by_key called with invalid "
                       "bounds");
      }

      if (low == high)
         return;

      for (I4 i = low + 1; i <= high; ++i) {
         I4 j = i;
         while (j > low && vec(0, j - 1) > vec(0, j)) {
            swap(vec, j - 1, j);
            --j;
         }
      }
   }
   KOKKOS_INLINE_FUNCTION static bool is_sorted(Array2DI4 &vec) {
      bool sorted = true;
      const I4 N  = vec.extent(1) - 1;
      for (I4 I = 0; I < N && sorted; ++I)
         if (vec(0, I + 1) < vec(0, I))
            sorted = false;
      return sorted;
   }
   KOKKOS_INLINE_FUNCTION static I4 search(Array1DI4 &vec, const I4 x) {
      I4 low = 0, high = vec.extent(0) - 1;
      while (low <= high) {
         const I4 mid = low + (high - low) / 2;
         if (vec(mid) == x)
            return mid;
         else if (vec(mid) < x)
            low = mid + 1;
         else
            high = mid - 1;
      }
      // If we reach here, then element was not present
      return -1;
   }
   KOKKOS_INLINE_FUNCTION static bool found_in_list(const Array1DI4 &List,
                                                    const I4 N, const I4 X) {
      bool found = false;
      for (I4 I = 0; I < N && !found; ++I)
         if (X == List(I))
            found = true;
      return found;
   }

 public:
   MasksAndCoefficients(HorzMesh const *Mesh, VertCoord const *VCoord,
                        const Array3DReal DerivTwo, Array1DI4 NAdvCellsForEdge,
                        Array2DI4 AdvCellsForEdge, Array2DReal AdvMaskHighOrder,
                        Array2DReal AdvCoefs, Array2DReal AdvCoefs3rd);

   KOKKOS_FUNCTION void operator()(const int IEdge) const {

      // Array1DI4 PatchCellList = Kokkos::subview(PatchCellLists, IEdge,
      // Kokkos::ALL); for (I4 I=0; I< PatchCellList.extent(0))
      //   PatchCellList[I] = -1;
      NAdvCellsForEdge(IEdge) = 0;
      Array1DI4 CellIndex     = Kokkos::subview(CellIndx, IEdge, Kokkos::ALL);
      Array2DI4 CellIndexSorted =
          Kokkos::subview(CellIndxSorted, IEdge, Kokkos::ALL, Kokkos::ALL);
      for (unsigned I = 0; I < CellIndexSorted.extent(0); ++I)
         for (unsigned K = 0; K < CellIndexSorted.extent(1); ++K)
            CellIndexSorted(I, K) = MaxI4;

      const int Cell1 = CellsOnEdge(IEdge, 0);
      const int Cell2 = CellsOnEdge(IEdge, 1);

      // at boundaries, must stay at low order
      const int NLyr = AdvMaskHighOrder.extent(1);
      for (int K = 0; K < NLyr; ++K) {
         if (BoundaryCell(Cell1, K) == 1 or BoundaryCell(Cell2, K) == 1) {
            AdvMaskHighOrder(IEdge, K) = 0._Real;
         } else {
            AdvMaskHighOrder(IEdge, K) = 1._Real;
         }
      }

      for (int J = 0; J < NEdgesOnCell(Cell1); ++J) {
         if (CellsOnCell(Cell1, J) == NCellsGlobal) {
            for (int K = 0; K < NLyr; ++K) {
               AdvMaskHighOrder(IEdge, K) = 0._Real;
            }
         }
      }
      for (int J = 0; J < NEdgesOnCell(Cell2); ++J) {
         if (CellsOnCell(Cell2, J) == NCellsGlobal) {
            for (int K = 0; K < NLyr; ++K) {
               AdvMaskHighOrder(IEdge, K) = 0._Real;
            }
         }
      }

      // do only if this edge flux is needed to update owned cells
      if (Cell1 < NCellsAll && Cell2 < NCellsAll) {
         // Insert cellsOnEdge to list of advection cells
         // insert_into_list(PatchCellList,Cell1);
         // insert_into_list(PatchCellList,Cell2);
         CellIndex(0)          = Cell1;
         CellIndex(1)          = Cell2;
         CellIndexSorted(0, 0) = CellID(Cell1);
         CellIndexSorted(1, 0) = Cell1;
         CellIndexSorted(0, 1) = CellID(Cell2);
         CellIndexSorted(1, 1) = Cell2;
         int N                 = 2;
         // Build unique list of cells used for advection on edge
         // by expanding to the extended neighbor cells
         for (int I = 0; I < NEdgesOnCell(Cell1); ++I) {
            const I4 CellOnCell = CellsOnCell(Cell1, I);
            if (!found_in_list(CellIndex, N, CellOnCell)) {
               CellIndex(N)          = CellOnCell;
               CellIndexSorted(0, N) = CellID(CellOnCell);
               CellIndexSorted(1, N) = CellOnCell;
               ++N;
            }
         }
         for (int I = 0; I < NEdgesOnCell(Cell2); ++I) {
            const I4 CellOnCell = CellsOnCell(Cell2, I);
            if (!found_in_list(CellIndex, N, CellOnCell)) {
               CellIndex(N)          = CellOnCell;
               CellIndexSorted(0, N) = CellID(CellOnCell);
               CellIndexSorted(1, N) = CellOnCell;
               ++N;
            }
         }
         // sort the cell indices by cellID
         sort_by_key(CellIndexSorted, 0, CellIndexSorted.extent(1) - 1);

         Array1DI4 keys   = Kokkos::subview(CellIndexSorted, 0, Kokkos::ALL);
         Array1DI4 values = Kokkos::subview(CellIndexSorted, 1, Kokkos::ALL);
         //  store local cell indices for high-order calculations
         NAdvCellsForEdge(IEdge) = N;
         for (int ICell = 0; ICell < N; ++ICell)
            AdvCellsForEdge(IEdge, ICell) = values(ICell);
         // equation 7 in Skamarock, W. C., & Gassmann, A. (2011):
         // F(u,psi)_{i+1/2} = u_{i+1/2} *
         //  [   1/2 (psi_{i+1} + psi_i)                       term 1
         //    - 1/12(dx^2psi_{i+1} + dx^2psi_i)               term 2
         //    + sign(u) beta/12 (dx^2psi_{i+1} - dx^2psi_i)]  term 3
         //                                         (note minus sign)
         //
         // advCoefs accounts for terms 1 and 2 in SG11 equation 7.
         // Term 1 is the 2nd-order flux-function term. advCoefs
         // accounts for this with the "+ 0.5" lines below. In the
         // advection routines that use these coefficients, the
         // 2nd-order flux loop is then skipped. Term 2 is the
         // 4th-order flux-function term. advCoefs accounts for
         // term 3, the beta term. beta > 0 corresponds to the
         // third-order flux function. The - sign in the derivTwo
         // accumulation is for the i+1 part of term 3, while
         // the + sign is for the i part.

         for (int I = 0; I < NAdvCellsMax; ++I) {
            AdvCoefs(I, IEdge)    = 0._Real;
            AdvCoefs3rd(I, IEdge) = 0._Real;
         }
         // pull together third and fourth order contributions to the flux first
         // from cell1
         Array1DI4 keys_edge = Kokkos::subview(
             keys, Kokkos::make_pair(0, NAdvCellsForEdge(IEdge)));
         if (const I4 I = search(keys_edge, CellID(Cell1)); -1 != I) {
            AdvCoefs(I, IEdge) += DerivTwo(0, 0, IEdge);
            AdvCoefs3rd(I, IEdge) += DerivTwo(0, 0, IEdge);
         }
         for (int ICell = 0; ICell < NEdgesOnCell(Cell1); ++ICell) {
            if (const I4 I =
                    search(keys_edge, CellID(CellsOnCell(Cell1, ICell)));
                -1 != I) {
               AdvCoefs(I, IEdge) += DerivTwo(ICell + 1, 0, IEdge);
               AdvCoefs3rd(I, IEdge) += DerivTwo(ICell + 1, 0, IEdge);
            }
         }
         // pull together third and fourth order contributions to the flux first
         // from cell2
         if (const I4 I = search(keys_edge, CellID(Cell2)); -1 != I) {
            AdvCoefs(I, IEdge) += DerivTwo(0, 1, IEdge);
            AdvCoefs3rd(I, IEdge) -= DerivTwo(0, 1, IEdge);
         }
         for (int ICell = 0; ICell < NEdgesOnCell(Cell2); ++ICell) {
            if (const I4 I =
                    search(keys_edge, CellID(CellsOnCell(Cell2, ICell)));
                -1 != I) {
               AdvCoefs(I, IEdge) += DerivTwo(ICell + 1, 1, IEdge);
               AdvCoefs3rd(I, IEdge) -= DerivTwo(ICell + 1, 1, IEdge);
            }
         }
         for (int ICell = 0; ICell < NAdvCellsForEdge(IEdge); ++ICell) {
            AdvCoefs(ICell, IEdge) *= -DcEdge(IEdge) * DcEdge(IEdge) / 12._Real;
            AdvCoefs3rd(ICell, IEdge) *=
                -DcEdge(IEdge) * DcEdge(IEdge) / 12._Real;
         }
         // 2nd order centered contribution place this in the main flux weights
         if (const I4 I = search(keys_edge, CellID(Cell1)); -1 != I) {
            AdvCoefs(I, IEdge) += 0.5_Real;
         }
         if (const I4 I = search(keys_edge, CellID(Cell2)); -1 != I) {
            AdvCoefs(I, IEdge) += 0.5_Real;
         }
         // multiply by edge length - thus the flux is just dt*ru times the
         // results of the vector-vector multiply
         for (int ICell = 0; ICell < NAdvCellsForEdge(IEdge); ++ICell) {
            AdvCoefs(ICell, IEdge) *= DvEdge(IEdge);
            AdvCoefs3rd(ICell, IEdge) *= DvEdge(IEdge);
         }
      }
   }

 private:
   const I4 MaxI4 = std::numeric_limits<I4>::max();
   const I4 NCellsGlobal;
   const I4 NCellsAll;
   const I4 NAdvCellsMax;
   Array2DI4 PatchCellLists;
   Array1DI4 NAdvCellsForEdge;
   Array2DI4 AdvCellsForEdge;
   Array1DI4 NEdgesOnEdge;
   Array1DI4 NEdgesOnCell;
   Array2DI4 CellIndx;
   Array3DI4 CellIndxSorted;
   Array1DI4 CellID;
   Array2DI4 EdgesOnEdge;
   Array2DI4 CellsOnCell;
   Array2DI4 CellsOnEdge;
   Array1DReal DcEdge;
   Array1DReal DvEdge;
   Array2DReal AdvCoefs;
   Array2DReal AdvCoefs3rd;
   Array2DReal AdvMaskHighOrder;
   Array2DReal BoundaryCell;
   Array3DReal DerivTwo;
};

// Reconstruct edge normal vector field at cell centers
class VectorReconOnCell {
 public:
   VectorReconOnCell(HorzMesh const *Mesh);
   // Currently only support computing Zonal/Meridional (X/Y) for
   // spherical (planar) meshes on a single vertical layer
   KOKKOS_FUNCTION void operator()(const Array1DReal &UReconX,
                                   const Array1DReal &UReconY, int ICell,
                                   const Array1DReal &VecEdge) const {

      Real Ux = 0._Real, Uy = 0._Real, Uz = 0._Real;

      for (int J = 0; J < NEdgesReconOnCell(ICell); ++J) {
         const I4 JEdge   = ReconStencilCell(ICell, J);
         const Real Field = VecEdge(JEdge);

         Ux += ReconWeightsCell(ICell, 0, J) * Field;
         Uy += ReconWeightsCell(ICell, 1, J) * Field;
         Uz += ReconWeightsCell(ICell, 2, J) * Field;
      }

      if (OnSphere) {
         const Real CLat = Math::cos(LatCell(ICell));
         const Real SLat = Math::sin(LatCell(ICell));
         const Real CLon = Math::cos(LonCell(ICell));
         const Real SLon = Math::sin(LonCell(ICell));

         // cartesian to local geographic
         UReconX(ICell) = -SLon * Ux + CLon * Uy;
         UReconY(ICell) = -(CLon * Ux + SLon * Uy) * SLat + Uz * CLat;
      } else {
         UReconX(ICell) = Ux;
         UReconY(ICell) = Uy;
      }
   }

 private:
   bool OnSphere;
   Array1DI4 NEdgesReconOnCell;
   Array2DI4 ReconStencilCell;
   Array3DReal ReconWeightsCell;
   Array1DReal LatCell;
   Array1DReal LonCell;
};
} // namespace OMEGA
#endif
