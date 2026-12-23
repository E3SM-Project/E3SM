(omega-dev-tend-terms)=

# Tendency Terms

The tendency terms are each implemented as a separate functor. They contain
private member variables to store any constant data needed for computation.
This data is initialized during construction and comes from either an instance
of the `HorzMesh` class or a `Config` object, which are passed as arguments to
the constructor:
```c++
   auto Mesh = OMEGA::HorzMesh::getDefault();
   auto VCoord = OMEGA::VertCoord::getDefault();
   OMEGA::PseudoThicknessFluxDivOnCell ThickFluxDivOnC(Mesh, VCoord);
```

Each functor computes tendency values across the active layers at a given mesh
element. It takes the mesh element index and arrays computed by
[Auxiliary Variables](#omega-dev-aux-vars) classes. The tendency array is
updated with the contribution from that term. Functors are used in an outer
parallel loop over mesh elements:
```c++
   OMEGA::parallelForOuter(
       "thickness-flux-divergence", {Mesh->NCellsOwned},
       KOKKOS_LAMBDA(int ICell, const OMEGA::TeamMember &Team) {
          ThickFluxDivOnC(Team, ThicknessTend, ICell, ThickFluxEdge,
                          NormalVelEdge);
       });
```

The following tendency terms for the shallow water equations are currently
implemented:
- `PseudoThicknessFluxDivOnCell`
- `PotentialVortHAdvOnEdge`
- `KEGradOnEdge`
- `SSHGradOnEdge`
- `VelocityDiffusionOnEdge`
- `VelocityHyperDiffOnEdge`
- `SfcStressForcingOnEdge`
- `BottomDragOnEdge`
- `TracerHorzAdvOnCell`
- `TracerDiffOnCell`
- `TracerHyperDiffOnCell`
- `SfcThicknessForcingOnCell`
- `SfcTracerForcingOnCell`
- `SurfaceTracerRestoringOnCell`

## See Also

Additional information on forcing (surface stress, surface mass and tracer flux forcing, and
surface tracer restoring) is detailed in [](omega-dev-forcing).
