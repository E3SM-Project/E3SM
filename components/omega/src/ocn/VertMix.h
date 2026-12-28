#ifndef OMEGA_VERTMIX_H
#define OMEGA_VERTMIX_H
//===-- ocn/VertMix.cpp - Vertical Mixing Coefficients -----------*- C++
//-*-===//
//
/// \file
/// \brief Contains functors for calculating vertical diffusivity and viscosity
///
/// This header defines functors to be called by the time-stepping scheme
/// to calculate the vertical diffusivity and viscosity
//
//===----------------------------------------------------------------------===//

#include "AuxiliaryState.h"
#include "Config.h"
#include "HorzMesh.h"
#include "MachEnv.h"
#include "MathUtils.h"
#include "OmegaKokkos.h"
#include "TimeMgr.h"
#include "VertCoord.h"
#include <string>

namespace OMEGA {

class ConvectiveMix {
 public:
   bool Enabled = true; ///< Enable convective mixing flag

   // Convective mixing parameters
   Real ConvDiff =
       1.0; ///< Convective vertical viscosity and diffusivity (m^2 s^-1)
   Real ConvTriggerBVF = 0.0; ///< Reference density (kg m^-3) at (T,S)=(0,0)

   /// Constructor for ConvectiveMix
   ConvectiveMix(const VertCoord *VCoord);

   KOKKOS_FUNCTION void
   operator()(const TeamMember &Team, Array2DReal VertDiff,
              Array2DReal VertVisc, I4 ICell,
              const Array2DReal &BruntVaisalaFreqSq,
              const Array1DI4 &KPPBoundaryLayerIndex) const {

      const I4 KMin = MinLayerCell(ICell) + 1;
      const I4 KMax = MaxLayerCell(ICell);

      parallelForInner(
          Team, Range{KMin, KMax}, INNER_LAMBDA(int K) {
             // KPP is enabled when the index array is not empty
             const bool KPPEnabled = KPPBoundaryLayerIndex.data();
             const bool ApplyConv =
                 (!KPPEnabled) || (K > KPPBoundaryLayerIndex(ICell) + 1);

             if (ApplyConv && BruntVaisalaFreqSq(ICell, K) < ConvTriggerBVF) {
                VertDiff(ICell, K) += ConvDiff;
                VertVisc(ICell, K) += ConvDiff;
             }
          });
   }

 private:
   Array1DI4 MinLayerCell;
   Array1DI4 MaxLayerCell;
};

class ShearMix {
 public:
   bool Enabled = true; ///< Enable shear mixing flag

   // Shear mixing parameters
   Real BaseShearValue = 0.005; ///< Base shear vertical viscosity and
                                ///< diffusivity (m^2 s^-1) of LMD94
   Real ShearRiCrit    = 0.7;   ///< Critical Richardson number of LMD94
   Real ShearExponent =
       3.0; /// Exponent value used interior shear mixing calculation of LMD94

   /// Constructor for ShearMix
   ShearMix(const VertCoord *VCoord);

   KOKKOS_FUNCTION void
   operator()(const TeamMember &Team, Array2DReal VertDiff,
              Array2DReal VertVisc, I4 ICell,
              const Array2DReal &GradRichNumSmoothed) const {

      const I4 KMin = MinLayerCell(ICell) + 1;
      const I4 KMax = MaxLayerCell(ICell);

      parallelForInner(
          Team, Range{KMin, KMax}, INNER_LAMBDA(int K) {
             if (GradRichNumSmoothed(ICell, K) <= 0.0_Real) {
                VertDiff(ICell, K) += BaseShearValue;
                VertVisc(ICell, K) += BaseShearValue;
             } else if (GradRichNumSmoothed(ICell, K) > 0.0_Real &&
                        GradRichNumSmoothed(ICell, K) < ShearRiCrit) {
                VertDiff(ICell, K) +=
                    Math::pow(
                        1.0_Real -
                            (GradRichNumSmoothed(ICell, K) / ShearRiCrit) *
                                (GradRichNumSmoothed(ICell, K) / ShearRiCrit),
                        ShearExponent) *
                    BaseShearValue;
                VertVisc(ICell, K) +=
                    Math::pow(
                        1.0_Real -
                            (GradRichNumSmoothed(ICell, K) / ShearRiCrit) *
                                (GradRichNumSmoothed(ICell, K) / ShearRiCrit),
                        ShearExponent) *
                    BaseShearValue;
             }
          });
   }

 private:
   Array1DI4 MinLayerCell;
   Array1DI4 MaxLayerCell;
};

/// Class for Gradient Richardson Number calculation
class GradRichardsonNum {
 public:
   Real RiInitValue = 100.0_Real; ///< Initial Richardson number value

   /// constructor declaration
   GradRichardsonNum(const HorzMesh *Mesh, const VertCoord *VCoord);

   //   The functor takes the full arrays of Richardson number (inout),
   //   the index ICell, and normal and tangential velocities as inputs,
   //   and outputs the Richardson number.
   KOKKOS_FUNCTION void
   operator()(const TeamMember &Team, Array2DReal GradRichNum, I4 ICell,
              const Array2DReal &NormalVelocity,
              const Array2DReal &TangentialVelocity,
              const Array2DReal &BruntVaisalaFreqSq) const {

      const I4 KMin = MinLayerCell(ICell) + 1;
      const I4 KMax = MaxLayerCell(ICell);

      ScratchArray1DReal GradRichNumNorm(teamScratch(Team), NVertLayers);
      ScratchArray1DReal GradRichNumTmp(teamScratch(Team), NVertLayers);

      parallelForInner(
          Team, Range{KMin, KMax}, INNER_LAMBDA(int K) {
             GradRichNumNorm(K) = 1.0e-12_Real;
             GradRichNumTmp(K)  = RiInitValue;
          });

      for (int J = 0; J < NEdgesOnCell(ICell); ++J) {
         I4 JEdge = EdgesOnCell(ICell, J);
         I4 JCell = CellsOnCell(ICell, J);

         const I4 MinLyrEdgeBot = MinLayerEdgeBot(JEdge);
         const I4 MaxLyrEdgeTop = MaxLayerEdgeTop(JEdge);

         parallelForInner(
             Team, Range{MinLyrEdgeBot + 1, MaxLyrEdgeTop},
             INNER_LAMBDA(int K) {
                I4 K1 = K - 1;
                I4 K2 = K;

                Real DNormVel =
                    NormalVelocity(JEdge, K1) - NormalVelocity(JEdge, K2);
                Real DTanVel = TangentialVelocity(JEdge, K1) -
                               TangentialVelocity(JEdge, K2);
                Real DzEdge =
                    0.5_Real * (GeomZMid(ICell, K1) + GeomZMid(JCell, K1) -
                                (GeomZMid(ICell, K2) + GeomZMid(JCell, K2)));
                Real ShearSquared =
                    (Math::pow<2>(DNormVel) + Math::pow<2>(DTanVel)) /
                    Math::pow<2>(DzEdge);
                Real RiEdge =
                    Math::max(0.0_Real,
                              0.5_Real * (BruntVaisalaFreqSq(ICell, K2) +
                                          BruntVaisalaFreqSq(JCell, K2))) /
                    (ShearSquared + 1.0e-12_Real);

                Real Weight = 0.25_Real * DcEdge(JEdge) * DvEdge(JEdge);
                GradRichNumNorm(K) += Weight;
                GradRichNumTmp(K) += Weight * RiEdge;
             });
      }

      parallelForInner(
          Team, Range{KMin, KMax}, INNER_LAMBDA(int K) {
             GradRichNum(ICell, K) = GradRichNumTmp(K) / GradRichNumNorm(K);
          });
   }

 private:
   Array2DReal GeomZMid;
   Array2DI4 EdgesOnCell;
   Array2DI4 CellsOnCell;
   Array2DI4 CellsOnEdge;
   Array1DI4 NEdgesOnCell;
   Array1DI4 MinLayerCell;
   Array1DI4 MaxLayerCell;
   Array1DI4 MinLayerEdgeBot;
   Array1DI4 MaxLayerEdgeTop;
   Array1DI4 MaxLayerEdgeBot;
   Array1DReal DcEdge;
   Array1DReal DvEdge;
   I4 NVertLayers;
   I4 NCellsAll;
};

/// Class for Gradient Richardson Number calculation
class OneTwoOneFilter {
 public:
   I4 RiSmoothLoops = 2; ///< Number of smoothing loops for Richardson number

   /// constructor declaration
   OneTwoOneFilter(const VertCoord *VCoord);
   //   The functor takes the full arrays of Richardson number (inout),
   //   the index ICell, and normal and tangential velocities as inputs,
   //   and outputs the Richardson number.
   KOKKOS_FUNCTION void operator()(const TeamMember &Team, Array2DReal VarOut,
                                   I4 ICell, const Array2DReal &VarIn) const {

      const I4 MinLyrCell = MinLayerCell(ICell);
      const I4 MaxLyrCell = MaxLayerCell(ICell);

      ScratchArray2DReal VarTmp(teamScratch(Team), 2, NVertLayersP1);

      int Cur  = 0;
      int Next = 1;

      parallelForInner(
          Team, Range{MinLyrCell, MaxLyrCell + 1},
          INNER_LAMBDA(int K) { VarTmp(Cur, K) = VarIn(ICell, K); });

      teamBarrier(Team);

      for (int SmoothLoop = 0; SmoothLoop < RiSmoothLoops; ++SmoothLoop) {
         parallelForInner(
             Team, Range{MinLyrCell + 1, MaxLyrCell}, INNER_LAMBDA(int K) {
                // apply 1-2-1 filter
                VarTmp(Next, K) =
                    (VarTmp(Cur, K - 1) + 2.0_Real * VarTmp(Cur, K) +
                     VarTmp(Cur, K + 1)) /
                    4.0_Real;
             });

         singleInner(
             Team, INNER_LAMBDA() {
                VarTmp(Next, MinLyrCell)     = VarTmp(Cur, MinLyrCell);
                VarTmp(Next, MaxLyrCell + 1) = VarTmp(Cur, MaxLyrCell + 1);
             });

         teamBarrier(Team);

         Cur ^= 1;
         Next ^= 1;
      }

      parallelForInner(
          Team, Range{MinLyrCell, MaxLyrCell + 1},
          INNER_LAMBDA(int K) { VarOut(ICell, K) = VarTmp(Cur, K); });
   }

 private:
   I4 NVertLayersP1;
   Array1DI4 MinLayerCell;
   Array1DI4 MaxLayerCell;
};

/// Velocity vertical mixing
class VelVertMixSetupOnEdge {
 public:
   bool Enabled;
   bool ImplicitBottomDragEnabled;
   Real BottomDragCoeff;
   bool RayleighDampingEnabled; ///< Enable Rayleigh damping flag
   Real RayleighDampingCoeff;   ///< Rayleigh damping coefficient (s^-1)
   Real LocRhoSw;

   VelVertMixSetupOnEdge(const HorzMesh *Mesh, const VertCoord *VCoord);

   KOKKOS_FUNCTION void operator()(I4 IEdge, I4 K, I4 KMin, I4 KMax, Real DT,
                                   const Array2DReal &SpecVol,
                                   const Array2DReal &KineticEnergyCell,
                                   const Array2DReal &PseudoThickCell,
                                   const Array2DReal &VertVisc,
                                   const Array2DReal &NormalVelEdge, Real &G,
                                   Real &H, Real &X) const {

      // Implicit vertical mixing is solved using the diffusion-form
      // tridiagonal solver, `TriDiagDiffSolver`, provided by `TriDiagSolvers`.
      //
      // * Governing tridiagonal system:
      //
      //   -G_{k-1} Y_{k-1}
      //   + (G_{k-1} + G_k + H_k) Y_k
      //   - G_k Y_{k+1}
      //   = X_k
      //
      //   G: coefficient contributing to both diagonal and off-diagonal entries
      //   H: coefficient contributing only to the diagonal entry
      //   X: RHS vector
      //
      // * Matrix structure:
      //
      //   [ D G 0   ... 0 ][ ]   [ ]  : k = 0
      //   [ G D G   ... 0 ][ ]   [ ]
      //   [ 0 G D G ... 0 ][ ]   [ ]
      //   [      ...      ][Y] = [X]
      //   [ 0 ... G D G 0 ][ ]   [ ]
      //   [ 0 ... 0 G D G ][ ]   [ ]
      //   [ 0 ... 0 0 G D ][ ]   [ ]  : k = NVertLayers - 1
      //
      //   where D = G_{k-1} + G_k + H_k
      //
      //   G_k = [DT * VertVisc_k^top / (Rho_0 * SpecVol_k^top)]
      //         / PseudoThick_k^top
      //   H_k = PseudoThick_k * (1 + DT * RayleighDampingCoeff), plus
      //         implicit bottom-drag contribution
      //   X_k = PseudoThick_k * NormVel_k

      // Fill values
      G = 0.0_Real;
      H = 1.0_Real;
      X = 0.0_Real;

      const I4 JCell0 = CellsOnEdge(IEdge, 0);
      const I4 JCell1 = CellsOnEdge(IEdge, 1);

      const Real PseudoThickEdgeK =
          0.5_Real * (PseudoThickCell(JCell0, K) + PseudoThickCell(JCell1, K));

      H = PseudoThickEdgeK;

      // Rayleigh damping: a linear drag on momentum applied in every active
      // layer. Treated implicitly, so it is unconditionally stable for any
      // DT * RayleighDampingCoeff.
      if (RayleighDampingEnabled) {
         H += DT * RayleighDampingCoeff * PseudoThickEdgeK;
      }

      // Unknown is NormVel^{n+1}.
      X = PseudoThickEdgeK * NormalVelEdge(IEdge, K);

      // Implicit bottom drag boundary condition (applied at the lowest layer)
      // sqrt(2.0*(0.5*KECell0 + 0.5*KECell1)) = sqrt(KECell0 + KECell1)
      if (ImplicitBottomDragEnabled && K == KMax) {
         const Real SpecVolEdgeK =
             0.5_Real * (SpecVol(JCell0, K) + SpecVol(JCell1, K));
         const Real VelNormEdge = Math::sqrt(KineticEnergyCell(JCell0, K) +
                                             KineticEnergyCell(JCell1, K));

         H += DT * BottomDragCoeff * VelNormEdge / (LocRhoSw * SpecVolEdgeK);
      }

      if (K < KMax) {
         const Real PseudoThickEdgeKp1 =
             0.5_Real *
             (PseudoThickCell(JCell0, K + 1) + PseudoThickCell(JCell1, K + 1));

         const Real PseudoThickEdgeBot =
             0.5_Real * (PseudoThickEdgeK + PseudoThickEdgeKp1);

         // Interpolation from cell center to top using
         // the two-point linear interpolation
         const Real SpecVolEdgeBot =
             (0.5_Real * (SpecVol(JCell0, K) + SpecVol(JCell1, K)) *
                  PseudoThickEdgeKp1 +
              0.5_Real * (SpecVol(JCell0, K + 1) + SpecVol(JCell1, K + 1)) *
                  PseudoThickEdgeK) /
             (PseudoThickEdgeK + PseudoThickEdgeKp1);

         const Real ViscAlphaEdgeBot =
             0.5_Real * (VertVisc(JCell0, K + 1) + VertVisc(JCell1, K + 1)) /
             (LocRhoSw * SpecVolEdgeBot);

         G = DT * ViscAlphaEdgeBot / PseudoThickEdgeBot;
      }
   }

 private:
   I4 NVertLayers;
   Array2DI4 CellsOnEdge;
   Array2DReal EdgeMask;
   Array1DI4 MinLayerEdgeBot;
   Array1DI4 MaxLayerEdgeTop;
};

// Tracer vertical mixing term
class TracerVertMixSetupOnCell {
 public:
   bool Enabled;
   Real LocRhoSw;

   TracerVertMixSetupOnCell(const HorzMesh *Mesh, const VertCoord *VCoord);

   KOKKOS_FUNCTION void operator()(I4 L, I4 ICell, I4 K, I4 KMin, I4 KMax,
                                   Real DT, const Array2DReal &SpecVol,
                                   const Array2DReal &PseudoThickCell,
                                   const Array2DReal &VertDiff,
                                   const Array3DReal &TracersOnCell, Real &G,
                                   Real &H, Real &X) const {

      // Implicit vertical mixing is solved using the diffusion-form
      // tridiagonal solver, `TriDiagDiffSolver`, provided by `TriDiagSolvers`.
      //
      // * Governing tridiagonal system:
      //
      //   -G_{k-1} Y_{k-1}
      //   + (G_{k-1} + G_k + H_k) Y_k
      //   - G_k Y_{k+1}
      //   = X_k
      //
      //   G: coefficient contributing to both diagonal and off-diagonal entries
      //   H: coefficient contributing only to the diagonal entry
      //   X: RHS vector
      //
      // * Matrix structure:
      //
      //   [ D G 0   ... 0 ][ ]   [ ]  : k = 0
      //   [ G D G   ... 0 ][ ]   [ ]
      //   [ 0 G D G ... 0 ][ ]   [ ]
      //   [      ...      ][Y] = [X]
      //   [ 0 ... G D G 0 ][ ]   [ ]
      //   [ 0 ... 0 G D G ][ ]   [ ]
      //   [ 0 ... 0 0 G D ][ ]   [ ]  : k = NVertLayers - 1
      //
      //   where D = G_{k-1} + G_k + H_k
      //
      //   G_k = [DT * VertDiff_k^top / (Rho_0 * SpecVol_k^top)]
      //         / PseudoThick_k^top
      //   H_k = PseudoThick_k
      //   X_k = PseudoThick_k * Phi_k

      // Fill values
      G = 0.0_Real;
      H = 1.0_Real;
      X = 0.0_Real;

      const Real PseudoThickCellK = PseudoThickCell(ICell, K);

      H = PseudoThickCellK;

      // Unknown is Phi^{n+1}.
      X = PseudoThickCellK * TracersOnCell(L, ICell, K);

      if (K < KMax) {

         const Real PseudoThickCellKp1 = PseudoThickCell(ICell, K + 1);

         const Real PseudoThickCellBot =
             0.5_Real * (PseudoThickCellK + PseudoThickCellKp1);

         // Interpolation from cell center to top using
         // the two-point linear interpolation
         const Real SpecVolCellBot =
             (SpecVol(ICell, K) * PseudoThickCellKp1 +
              SpecVol(ICell, K + 1) * PseudoThickCellK) /
             (PseudoThickCellK + PseudoThickCellKp1);

         const Real DiffAlphaCellBot =
             VertDiff(ICell, K + 1) / (LocRhoSw * SpecVolCellBot);

         G = DT * DiffAlphaCellBot / PseudoThickCellBot;
      }
   }

 private:
   I4 NVertLayers;
   Array1DI4 MinLayerCell;
   Array1DI4 MaxLayerCell;
};

/// Class for Vertical Mixing Coefficient (VertMix) calculations
class VertMix {
 public:
   /// Get instance of VertMix
   static VertMix *getInstance();

   /// Destroy instance (frees Kokkos views)
   static void destroyInstance();

   Array2DReal VertDiff;    ///< Vertical diffusivity field (m^2 s^-1)
   Array2DReal VertVisc;    ///< Vertical viscosity field (m^2 s^-1)
   Array2DReal GradRichNum; ///< Gradient Richardson number field
   Array2DReal
       GradRichNumSmoothed; ///< Smoothed Gradient Richardson number field

   /// Background+shear-only mixing from the previous step, snapshotted
   /// before the KPP merge; used by KPP's MatchBoth to join its profile
   /// to the interior scheme. Only kept up to date when MatchBoth is active.
   Array2DReal InteriorVertDiff;
   Array2DReal InteriorVertVisc;

   // TODO: Temporary handling of TangentialVelocity
   Array2DReal TangentialVelocity; ///< Tangential velocity

   std::string VertDiffFldName; ///< Field name for vertical diffusivity
   std::string VertViscFldName; ///< Field name for vertical viscosity
   std::string
       GradRichNumFldName; ///< Field name for gradient Richardson number
   std::string GradRichNumSmoothedFldName; ///< Field name for smoothed gradient
                                           ///< Richardson number
   std::string VertMixGroupName;           ///< VertMix group name (for config)
   std::string Name;                       ///< Name of this VertMix instance

   // Background mixing parameters
   Real BackDiff = 1.0e-5; ///< Background vertical diffusivity (m^2 s^-1)
   Real BackVisc = 1.0e-4; ///< Background vertical viscosity (m^2 s^-1)

   ConvectiveMix
       ComputeVertMixConv;       ///< Functor for Convective VertMix calculation
   ShearMix ComputeVertMixShear; ///< Functor for Shear VertMix calculation
   GradRichardsonNum
       ComputeGradRichardsonNum; ///< Functor for Gradient Richardson Number
                                 ///< calculation
   OneTwoOneFilter ComputeOneTwoOneFilter; ///< Functor for 1-2-1 filtering

   VelVertMixSetupOnEdge VelVertMixSetup;
   TracerVertMixSetupOnCell TracerVertMixSetup;

   /// Compute vertical diffusivity and viscosity for all cells/layers
   void computeVertMix(const Array2DReal &NormalVelocity,
                       const Array2DReal &TangentialVelocity,
                       const Array2DReal &BruntVaisalaFreqSq);

   /// Initialize VertMix from config and mesh
   static void init();

   /// Apply implicit vertical mixing to velocities and tracers
   void VertMixImplicit(OceanState *State, AuxiliaryState *AuxState,
                        Array3DReal &TracerArray, int NTracers, int TimeLevel);

   /// Apply implicit vertical mixing to velocities
   void applyVelVertMixImplicit(OceanState *State,
                                const AuxiliaryState *AuxState,
                                int ThickTimeLevel, int VelTimeLevel);

   /// Apply implicit vertical mixing to tracers
   void applyTracerVertMixImplicit(OceanState *State,
                                   const AuxiliaryState *AuxState,
                                   Array3DReal &TracerArray, int NTracers,
                                   int ThickTimeLevel, int VelTimeLevel);

 private:
   /// Private constructor
   VertMix(const std::string &Name, const HorzMesh *Mesh,
           const VertCoord *VCoord);

   /// Private destructor
   ~VertMix();

   static VertMix *Instance; ///< Instance pointer

   // Delete copy and move constructors and assignment operators
   VertMix(const VertMix &)            = delete;
   VertMix &operator=(const VertMix &) = delete;
   VertMix(VertMix &&)                 = delete;
   VertMix &operator=(VertMix &&)      = delete;

   const HorzMesh *Mesh;    ///< Horizontal mesh
   const VertCoord *VCoord; ///< Vertical coordinate

   // Define fields and metadata
   void defineFields();

}; // End class VertMix

} // namespace OMEGA
#endif
