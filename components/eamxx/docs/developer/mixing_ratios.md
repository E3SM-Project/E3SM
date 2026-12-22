# Mixing Ratios and Dry Mass

This page describes how EAMxx defines the mass of a layer, which mixing ratios
the tracers hold, and which functions to use to convert between them and to
compute $R^*$, virtual temperature and layer thickness.

## Layer masses

- `pseudo_density` ($\delta p$, in Pa) is the total mass of a layer per unit
  area, times $g$. It is the same as HOMME's `dp3d`. It includes dry air and
  water vapor and, when [water loading](#water-loading) is on, the condensates.
- `pseudo_density_dry` ($\delta p_{dry}$) is the dry-air mass of the layer. It
  is computed in HommeDynamics (`Homme::ElementOps::compute_dp_dry`) as

$$
\delta p_{dry} = \delta p \, (1 - q_v - q_{cond}),
$$

where $q_{cond}$ is the sum of the condensate mixing ratios, and is zero when
water loading is off.

## Wet and dry mixing ratios

The tracers in the field manager (`qv`, `qc`, `qr`, `qi`, ...) are **wet**
mixing ratios: mass per unit total mass $\delta p$. This matches HOMME, where
`Q = Qdp/dp3d`.

Some processes, such as P3 and MAM4xx, work with **dry** mixing ratios (mass per
unit dry-air mass $\delta p_{dry}$) internally. They convert the tracers on
entry and convert back before returning them. The Confluence page
[Wet or Dry Mixing Ratios in EAMxx Processes](https://e3sm.atlassian.net/wiki/spaces/DOC/pages/3020980232/Wet+or+Dry+Mixing+Ratios+in+EAMxx+Processes)
lists the convention each process uses.

Use the `PhysicsFunctions` conversions, which take either the layer masses or
the dry-air mass fraction $q_{dry}$ (see below):

| Function | Formula |
| --- | --- |
| `calculate_drymmr_from_wetmmr_dp_based(wetmmr, pseudo_density, pseudo_density_dry)` | $q^{dry} = q^{wet} \, \delta p / \delta p_{dry}$ |
| `calculate_wetmmr_from_drymmr_dp_based(drymmr, pseudo_density, pseudo_density_dry)` | $q^{wet} = q^{dry} \, \delta p_{dry} / \delta p$ |
| `calculate_drymmr_from_wetmmr_q_dry(wetmmr, q_dry)` | $q^{wet} / q_{dry}$ |
| `calculate_wetmmr_from_drymmr_q_dry(drymmr, q_dry)` | $q^{dry} \, q_{dry}$ |
| `calculate_vmr_from_mmr_q_dry(gas_mol_weight, q_dry, mmr)` | $q^{wet} / q_{dry} \cdot M_{air}/M_{gas}$ |
| `calculate_mmr_from_vmr_q_dry(gas_mol_weight, q_dry, vmr)` | $\chi \, q_{dry} \cdot M_{gas}/M_{air}$ |

Do not write $1 - q_v$ (or $1 + q_v^{dry}$) for the dry-air fraction in new
code: it ignores the condensates. Compute $q_{dry}$ with `compute_q_dry`
instead, which is the one place the dry-air mass fraction is formed.
`calculate_wetmmr_from_drymmr_legacy(drymmr, qv_dry)` remains only for a
`BFB-only` branch in MAM (see below).

## Dry-air mass fraction and $R^*$

The dry-air mass fraction of a layer is

$$
q_{dry} = \frac{\delta p_{dry}}{\delta p} = 1 - q_v - q_{cond}.
$$

The gas constant of moist air, $R^*$, involves only dry air and vapor:

$$
R^* = R_d \, q_{dry} + R_v \, q_v ,
$$

where $q_{dry}$ and $q_v$ are both per unit total mass, so $q_v$ is the **wet**
vapor mixing ratio. The condensates have no partial pressure and enter only
through $q_{dry}$ (the zero volume condensates approximation). The virtual
temperature and the layer thickness follow from $R^*$:

$$
T_v = T \, \frac{R^*}{R_d} = T \left( q_{dry} + \frac{R_v}{R_d} \, q_v \right),
\qquad
\delta z = \frac{R_d}{g} \, \frac{\delta p \, T_v}{p}.
$$

These functions take $(q_{dry}, q_v)$:

| Where | Function |
| --- | --- |
| HOMME (C++) | `ElementOps::compute_q_dry(qv, qcond)`, `ElementOps::get_q_dry(...)`, `ElementOps::get_R_star(..., q_dry, qv, R)` |
| HOMME (Fortran) | `element_ops`: `get_q_dry(q_dry, Q)`, `get_R_star(R_star, q_dry, qv)` |
| EAMxx `PhysicsFunctions` | `calculate_virtual_temperature(T, q_dry, qv)`, `calculate_temperature_from_virtual_temperature(T_virtual, q_dry, qv)`, `calculate_dz(pseudo_density, p_mid, T_mid, q_dry, qv, water_loading)` |

In physics and diagnostics, compute $q_{dry}$ as $1 - q_v - q_{cond}$ with
`compute_q_dry` in `share/physics/eamxx_water_loading.hpp`. It sums the tracers
in `water_loading_condensates` when water loading is on, and no tracers
(so $q_{dry} = 1 - q_v$, exactly) when it is off. The conversions above
then reproduce the older $1 - q_v$ forms bit-for-bit, except
wet-from-dry, which is why MAM keeps a `BFB-only` branch for it.
With water loading on, `compute_q_dry` subtracts the condensates one at a
time, while HOMME's `ElementOps::compute_q_dry` computes
$(1 - q_v) - (q_c + q_r + q_i)$, so the two can differ at roundoff. This is
expected, not a bug.

!!! note "Stale `pseudo_density`"
    Physics changes $q_v$ and the condensates, but `pseudo_density` is not
    updated until the dycore recomputes it. The tracers are wet mixing ratios
    relative to this stale `pseudo_density`, so their masses
    ($q \, \delta p$) are still right. Processes and diagnostics use
    $q_{dry} = 1 - q_v - q_{cond}$, relative to the same stale
    `pseudo_density`, rather than `pseudo_density_dry/pseudo_density`. This is a
    uniform approximation, not the more accurate choice: during physics,
    `pseudo_density_dry` is still the exact dry-air mass, so
    `pseudo_density_dry/pseudo_density` is the more accurate dry fraction. What
    $1 - q_v - q_{cond}$ buys is one definition, used the same way with and
    without water loading, that extends how EAMxx already treats $q_v$ with the
    stale `pseudo_density` and so matches existing baselines. After physics,
    $q_{dry} \, \delta p = \delta p_{dry} - (\Delta q_v + \Delta q_{cond}) \, \delta p$:
    it equals the dry-air mass only if the changes conserve the water in the
    layer (such as phase changes among the listed condensates). Updating
    `pseudo_density` after each process will remove this approximation.

### Exceptions

These still use the dycore's dry-air mass `pseudo_density_dry` (and the dry
pressure `p_dry_mid`), as before water loading. With water loading on,
`pseudo_density_dry` also excludes the condensates. The two definitions agree
at the start of physics and drift apart as earlier processes change the water.

- **P3** converts between wet and dry mixing ratios with
  $\delta p / \delta p_{dry}$ (the `*_dp_based` functions), passes
  `pseudo_density_dry` and `p_dry_mid` to the microphysics, and rescales its
  temperature change by $\delta p_{dry} / \delta p$ to convert its dry-air
  heat capacity to the total-mass $c_p \, \delta p$ of the EAMxx energy. Its
  `dz` uses $q_{dry} = 1 - q_v - q_{cond}$, so P3 uses both definitions.
- **MAM optics** uses `pseudo_density_dry` as the layer mass for the aerosol
  optical depth, and **MAM wet scavenging** passes it to convective transport.
- **The relative humidity diagnostic** uses `p_dry_mid`, `pseudo_density` and
  `pseudo_density_dry` for saturation.
- **SHOC's** virtual potential temperature, $\theta (1 + z_{vir} q_v - q_c)$, is
  not the $R^*$ form above and omits rain and ice.

!!! warning "Pass the wet $q_v$"
    $q_{dry}$ and $q_v$ must be per unit total mass. Passing a dry vapor mixing
    ratio, or a dry mass as `pseudo_density`, gives the wrong $R^*$ and layer
    thickness.

The two-argument `calculate_virtual_temperature(T, qv)` and the four-argument
`calculate_dz(pseudo_density, p_mid, T_mid, qv)` compute
$R^* = R_d + (R_v - R_d) \, q_v$. That equals the formula above only when
there are no condensates ($q_{dry} = 1 - q_v$). With water loading off, the
model uses this formula, so results are bit-for-bit with earlier versions:

- HOMME's `get_R_star` and `PhysicsFunctions::calculate_dz` switch to it
  internally (through `use_moisture`/`WaterLoading` and the `water_loading`
  argument).
- `calculate_virtual_temperature(T, q_dry, qv)`, its inverse, and
  `calculate_dz` without the `water_loading` argument take no flag and always
  use the $(q_{dry}, q_v)$ form. Callers that must stay
  bit-for-bit, such as HommeDynamics, call the two-argument functions when
  water loading is off.

Those branches, and MAM's wet-from-dry conversion, are marked `BFB-only` in
the code. A follow-up PR can remove them; with water loading off, that
changes results only at roundoff.

The `VirtualTemperature`, `AtmosphereDensity`, `VerticalLayer` (z, geopotential,
height, dz), `VertContract` (dz weighting) and `AeroComCld` diagnostics always
use the $(q_{dry}, q_v)$ form, with $q_{dry} = 1 - q_v - q_{cond}$, with or
without water loading. With water loading off, they differ from the
two-argument formula only by roundoff.

## Water loading

Water loading makes the condensates part of the layer mass. It is controlled
by two `driver_options` parameters:

- `water_loading` (default `false`)
- `water_loading_condensates` (default `[qc, qr, qi]`): the tracers counted as
  condensates. `qm` is not in the list because it is the rime part of `qi`.

When water loading is on:

- $\delta p$ is total mass, including the condensates, and `pseudo_density_dry`
  and $q_{dry}$ exclude them.
- When HOMME applies the physics tendencies, the dry-air mass stays fixed, so
  changes in vapor and condensates (such as precipitation) change $\delta p$
  and the surface pressure.
- Physics processes get $q_{dry}$ from `compute_q_dry`. The atmosphere driver
  reads the condensate list and passes it to every process (in its parameters)
  and to the diagnostics (through `set_water_loading_condensates`, empty when
  water loading is off). Processes request the listed tracers and pass the
  list to `compute_q_dry`; none hardcodes it.

When water loading is off, results are bit-for-bit with earlier versions.
