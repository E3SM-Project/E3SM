# SHOC Richardson-Number Diffusion Damping

SHOC can apply a local gradient-Richardson-number damping factor to its
standard vertical eddy diffusivities for heat and momentum. This option is
disabled by default.

For each eligible model level, SHOC computes the gradient Richardson number
from the resolved buoyancy frequency and shear magnitude, then multiplies the
standard SHOC diffusivities by

\[
f_{Ri} = \frac{1}{1 + (Ri / Ri_{crit})^p}.
\]

The factor is between zero and one. Increasing static stability relative to
shear increases \(Ri\), which reduces both the heat and momentum
diffusivities. The existing cold-surface stable-PBL stopgap diffusivity formulation is
not changed by this option.

## Enabling Richardson-Number Damping

Enable the damping with:

``` {.shell .copy}
./atmchange shoc::ri_damping=true
```

When enabled, damping is subject to two optional restrictions, both enabled by
default:

- It is applied only in columns with negative SHOC kinematic surface buoyancy
  flux.
- It is applied only at model levels below the diagnosed PBL height.

Set either restriction to `false` to remove it; see
`ri_damping_sfc_flux_constraint` and `ri_damping_pbl_restrict` below.

The same controls are used by both the monolithic and GPU small-kernel SHOC
implementations.

## Parameters

All parameters are in the `shoc` namelist group and can be inspected with
`atmquery` or set with `atmchange`.

| Parameter | Default | Description |
| --- | ---: | --- |
| `shoc::ri_damping` | `false` | Enable local Richardson-number damping of the standard SHOC vertical eddy diffusivities. |
| `shoc::ri_damping_crit` | `0.25` | Critical Richardson number, \(Ri_{crit}\), in the damping factor. Smaller values cause damping to begin at lower stability. |
| `shoc::ri_damping_exponent` | `1.0` | Exponent, \(p\), in the damping factor. Larger values make the transition around `ri_damping_crit` sharper. |
| `shoc::ri_damping_sfc_flux_constraint` | `true` | When `true`, apply RI damping only if SHOC's kinematic surface buoyancy flux is negative. When `false`, surface-flux sign does not constrain RI damping. |
| `shoc::ri_damping_pbl_restrict` | `true` | When `true`, apply RI damping only below the diagnosed PBL height. When `false`, PBL height does not constrain RI damping. |

For example, the following configuration enables damping, sets a lower
critical Richardson number, and removes both default restrictions:

``` {.shell .copy}
./atmchange shoc::ri_damping=true
./atmchange shoc::ri_damping_crit=0.15
./atmchange shoc::ri_damping_exponent=2.0
./atmchange shoc::ri_damping_sfc_flux_constraint=false
./atmchange shoc::ri_damping_pbl_restrict=false
```

As with other EAMxx runtime parameters, do not edit generated namelist files
directly. Use `atmchange` and allow the case workflow to regenerate the model
inputs before running.
