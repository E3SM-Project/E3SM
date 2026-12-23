(omega-design-river-runoff-vertical-spreading)=
# Vertical Spreading of River Runoff

**Table of Contents**
1. [Overview](#1-overview)
2. [Requirements](#2-requirements)
3. [Algorithmic Formulation](#3-algorithmic-formulation)
4. [Design](#4-design)
5. [Verification and Testing](#5-verification-and-testing)

## 1 Overview

Omega adds all coupled surface freshwater to the top active layer of each
cell, in both the pseudo-thickness forcing and the surface tracer forcing.
River runoff that enters only the top layer can stratify a river mouth more
than is realistic and shut off vertical mixing there. MPAS-Ocean instead
spreads river runoff vertically with an exponential profile
(`config_flux_attenuation_coefficient_runoff`, 10 m in E3SM), putting
whatever remains below the deepest active layer into that layer.

This design adds vertical spreading of river runoff to Omega, with the same
exponential profile, but renormalized over each column rather than putting
the remainder in the bottom layer. It is separate from the horizontal
spreading of runoff onto ocean cells near river mouths, which E3SM does
through its runoff maps before the flux reaches the ocean. It changes only
the vertical distribution of the river runoff's mass and enthalpy: the
column totals, and so the energy and water exchanged with the coupler, are
unchanged. Other freshwater fluxes (rain, snow, evaporation, sea-ice melt
and ice runoff) still enter the top layer.

## 2 Requirements

### 2.1 Requirement: Exponential profile, renormalized

River runoff's mass and its enthalpy are spread vertically over the active
layers of each cell with the shape of the exponential profile MPAS-Ocean
uses, with the e-folding depth set by a config option. Each column receives
all of its runoff, in proportion to the profile, even where the column is
shallow compared with the e-folding depth. The remainder is not put in the
bottom layer, which in a shallow column can be most of the runoff in a thin
layer.

### 2.2 Requirement: Conservation

The column-integrated pseudo-thickness and heat tendencies from river runoff
are the same as without spreading, to round-off. The enthalpy passed back to
the coupler (`ExtraEnergyCell`) does not change.

### 2.3 Requirement: Consistent mass and enthalpy

The pseudo-thickness and temperature tendencies use the same fraction in each
layer, so runoff deposited in a layer always carries its enthalpy with it.

### 2.4 Requirement: Consistent KPP surface forcing

KPP's surface buoyancy flux and the surface tracer flux used for KPP's
non-local transport count only the part of the river runoff that enters the
top layer, as in MPAS-Ocean.

### 2.5 Requirement: Bit-for-bit when disabled

With vertical spreading disabled, which is the default in standalone runs,
results are bit-for-bit with the current code.

## 3 Algorithmic Formulation

With $z_s$ the height of the top interface of the top active layer
$k_{top}$, $z_k$ the height of the top interface of layer $k$, and $L$ the
e-folding depth, the exponential decay at interface $k$ is

$$
T_k = \exp\left(-\frac{z_s - z_k}{L}\right),
$$

so $T_{k_{top}} = 1$, and $T_{k_{bot}+1}$ is its value at the sea floor.
The fraction deposited in layer $k$ is

$$
f_k = \frac{T_k - T_{k+1}}{1 - T_{k_{bot}+1}},
\qquad k_{top} \le k \le k_{bot},
$$

which sums to 1 over the column. This is the renormalization that
E3SM-Ocean-Discussion/E3SM#190 adds to MPAS-Ocean's surface-flux and
subglacial-runoff profiles, applied here to river runoff. Where
the decay is complete within the column, $T_{k_{bot}+1}$ is below
round-off and the fractions are just the differences of $T$. If the column
is too thin for any decay ($1 - T_{k_{bot}+1} = 0$), all the runoff enters
the top layer.

Heights come from `GeomZInterface`, as for penetrating shortwave radiation.
As in MPAS-Ocean, the exponent is limited to $-100$ so that the exponential
cannot underflow. With spreading disabled, $T_k = 0$ below the top of the
column, so $f_{k_{top}} = 1$ and $f_k = 0$ below, exactly.

Given the river runoff mass flux $F_r$ (kg m⁻² s⁻¹), layer $k$ receives

$$
\left(\frac{\partial \tilde{h}_k}{\partial t}\right)_r = \frac{f_k F_r}{\rho_{sw}},
\qquad
\left(\frac{\partial (\tilde{h}\Theta)_k}{\partial t}\right)_r =
f_k F_r \, c_p \max(\Theta_{lim}, \Theta_{k_{top}}) \, H_{FluxFac},
$$

where the enthalpy of runoff uses the top-layer Conservative Temperature,
as the surface tracer forcing does today and as MPAS-Ocean does in every
layer. Salinity and other tracers are diluted through the pseudo-thickness
tendency, with no explicit term.

The KPP surface buoyancy flux and `SurfaceTracerFluxCell` use
$f_{k_{top}} F_r$ in place of $F_r$.

## 4 Design

### 4.1 Data types and parameters

#### 4.1.1 Parameters

A new group in the `Tendencies` config, following
`PenetratingShortwaveTendency`:

```yaml
Omega:
  Tendencies:
    SfcThicknessForcingTendencyEnable: false
    SfcTracerForcingTendencyEnable: false
    RiverRunoffVerticalSpreading:
      Enable: false
      AttenuationDepth: 10.0   # m
```

The CIME `coupled` overrides set `Enable: true`, matching E3SM's MPAS-Ocean
setting. Omega aborts if `Enable` is true and `AttenuationDepth` is not
positive.

#### 4.1.2 Class/structs/data types

A small struct in `SurfaceFlux.h`, shared by the tendency terms and KPP:

```c++
/// Vertical profile over which river runoff enters the ocean
struct RiverRunoffProfile {
   bool Enabled          = false;
   Real AttenuationDepth = 10.0_Real; ///< e-folding depth [m]

   /// Fraction of the river runoff in cell ICell deposited in layer K
   KOKKOS_INLINE_FUNCTION Real
   fraction(I4 ICell, I4 K, I4 KTop, I4 KBot,
            const Array2DReal &GeomZInterface) const;
};
```

`Tendencies` holds one `RiverRunoffProfile`, read from the config, and copies
it into `SfcThicknessForcingOnCell` and `SfcTracerForcingOnCell`.

### 4.2 Methods

- `sfcFreshWaterFlux` gains a `RiverRunoffFrac` argument that multiplies
  `RiverRunoffFlux`. Callers pass $f_{k_{top}}$; when spreading is disabled
  this is exactly 1, so the sum is unchanged bit for bit.
- The per-cell operators of `SfcThicknessForcingOnCell` and
  `SfcTracerForcingOnCell` take `GeomZInterface` and keep their existing
  fluxes in the top layer, with river runoff scaled by $f_{k_{top}}$.
  `ExtraEnergyCell` still uses the full river runoff, and
  `SurfaceTracerFluxCell` gets only the top-layer part.
- A new `spreadRiverRunoff()` method on each functor is a team kernel, like
  `PenetratingShortwaveOnCell`, that adds the share of the runoff's
  pseudo-thickness or enthalpy to each layer below the top.
  `Tendencies` launches it only when spreading is enabled.
- `KPPSurfaceForcingOnCell` holds a `RiverRunoffProfile` and uses
  $f_{k_{top}}$ in its freshwater flux. `KPPMix::computeKPPFields` takes the
  profile from the time stepper, which already passes it `UseTracerForcing`
  from `Tendencies`.

## 5 Verification and Testing

### 5.1 Test: Tendencies CTest

In `TendenciesTest`, set a river runoff flux in one cell and enable
spreading with an e-folding depth of half the column, so that
$T_{k_{bot}+1}$ is far from zero. Check that the pseudo-thickness tendency
in each layer matches $f_k F_r / \rho_{sw}$ computed on the host from
`GeomZInterface`, that the
column sums of the pseudo-thickness and temperature tendencies match the
unspread values, and that `SurfaceTracerFluxCell` holds only the top-layer
part. The existing surface forcing tests, run with spreading disabled, pass
unchanged.

Tests requirements 2.1, 2.2, 2.3 and 2.5.

### 5.2 Test: KPP surface buoyancy flux

In `KPPMixTest`, check that the surface buoyancy flux with spreading enabled
uses only the top-layer fraction of the river runoff.

Tests requirement 2.4.

### 5.3 Test: Polaris and coupled runs

The Polaris `omega_pr` suite is bit-for-bit, since spreading is disabled by
default. A coupled E3SM test with active runoff runs with spreading enabled
and changes answers.

Tests requirement 2.5.
