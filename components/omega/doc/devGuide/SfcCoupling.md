(omega-dev-sfc-coupling)=

# Surface Coupling

The `SfcCoupling` class manages the variables exchanged to (`o2x`) and from
(`x2o`) the coupler. It wraps the coupler's raw host buffers in unmanaged views
paired with device copies, unpacks imported fields directly into
[`Forcing`](#omega-dev-forcing) and `VertCoord::SurfacePressure` on device,
accumulates export fields over the coupling interval, and converts and packs
them back into `o2x`. Multiple named `SfcCoupling` instances can exist; each
instance is tracked in a static map called `AllSfcCoupling`.

## Initialization

The static method:
```c++
OMEGA::SfcCoupling::init(CouplingInitParams);
```
initializes the default `SfcCoupling` given a `CouplingInitParams` struct
(`NCouplerImports`, `NCouplerExports`, `ImportIdxMap`, `ExportIdxMap`,
`CouplingTimeStep`, and `CouplingLayout`, i.e. `MCT` or `MOAB`) supplied by the
coupler. `HorzMesh`, `Halo`, and `TimeStepper` must be initialized before
calling `init`. Required coupler field indices are resolved once at
construction (aborting if a required field is missing or out of range). A
pointer to the default instance can be retrieved using:
```c++
OMEGA::SfcCoupling *DefSfcCoupling = OMEGA::SfcCoupling::getDefault();
```

## Creation of non-default surface coupling objects

A non-default instance can be created with the static `create` method,
which returns a pointer to the newly created object:
```c++
OMEGA::SfcCoupling *NewSfcCoupling = OMEGA::SfcCoupling::create(
    Name, Params, Mesh, MeshHalo, Stepper);
```
Given its name, a pointer to a named instance can be obtained at any time:
```c++
OMEGA::SfcCoupling *NewSfcCoupling = OMEGA::SfcCoupling::get(Name);
```

## Data exchange

Before import/export, unmanaged host views must be attached to the raw coupler
data pointers:
```c++
SfcCoupling->attachData(CplToOcnData, OcnToCplData);
```
`attachData` wraps the raw host pointers in layout-strided unmanaged views
(`CplToOcnHost`, `OcnToCplHost`, handling `MCT` and `MOAB` strides) and
allocates matching device buffers (`CplToOcnDevice`, `OcnToCplDevice`, with
`OcnToCplDevice` zero-initialized so slots Omega does not pack stay zero).

At the start of each coupling interval, imported fields are copied to device
and unpacked directly into `Forcing` and `VertCoord::SurfacePressure` (with
halo exchanges and stress interpolation):
```c++
SfcCoupling->importFromCoupler(ForcingState, VCoord);
```

Each ocean time step, export fields are accumulated on device via a running
average:
```c++
SfcCoupling->updateExportFields(State, TracerArray, ForcingState, FrazilPtr,
                                VCoord);
```
Under `EosType::Teos10Eos`, surface conservative temperature is converted to
potential temperature (`Teos10Eos::calcPtFromCt`) each ocean time step before
averaging into `AvgSfcPotTemp` (in $^{\circ}\mathrm{C}$). Under `LinearEos`
and `ConstantEos`, temperature is averaged directly.

At the end of each coupling interval (and once in `ocnInit2`), accumulated
fields are converted to coupler units, packed into `OcnToCplDevice`, copied to
`OcnToCplHost`, and reset for the next interval:
```c++
SfcCoupling->exportToCoupler(State, FrazilPtr, VCoord);
```
Vector reconstruction of `AvgSfcNormalVelocity` and `AvgSfcSshGrad` to cell
centers, $^{\circ}\mathrm{C} \rightarrow \mathrm{K}$ and Absolute-to-Practical
Salinity conversions (via `Eos::SalinityConv`, clamped at zero; see
[EOS](EOS.md)), instantaneous `So_ssh` packing, and melt potential (`Fioo_q`)
calculation all run on device once per coupling interval inside
`exportToCoupler`. Under TEOS-10, `Fioo_q` reconstructs conservative temperature
from the interval-mean salinity and potential temperature via
`Teos10Eos::calcCtFromPt`. Completed coupling intervals can be queried with
`getNIntervals()`.

## Exchanged fields

### Imported (`x2o`)

| Coupler field | Units | Destination in Omega |
| --- | --- | --- |
| `Foxx_taux`, `Foxx_tauy` | $\mathrm{N\ m^{-2}}$ | `Forcing::SfcStressForcing` (`ZonalStressCell`, `MeridStressCell`) |
| `Foxx_swnet`, `Foxx_sen`, `Foxx_lat`, `Foxx_lwup`, `Faxa_lwdn`, `Fioi_melth` | $\mathrm{W\ m^{-2}}$ | `Forcing::TracerForcing` heat fluxes |
| `Faxa_snow`, `Faxa_rain`, `Foxx_evap`, `Fioi_meltw`, `Foxx_rofl`, `Foxx_rofi` | $\mathrm{kg\ m^{-2}\ s^{-1}}$ | `Forcing::TracerForcing` freshwater mass fluxes |
| `Fioi_salt` | $\mathrm{kg\ m^{-2}\ s^{-1}}$ | `Forcing::TracerForcing.SeaIceSaltFluxCell` |
| `Si_bpress`, `Sa_pslv` | $\mathrm{Pa}$ | `VertCoord::SurfacePressure` (`min(Si_bpress, MaxSeaIcePressure) + Sa_pslv - AtmRefP`) |
| `Si_ifrac` | $[0, 1]$ | `Forcing::IceFractionCell` |
| `So_duu10n` | $\mathrm{m^2\ s^{-2}}$ | `Forcing::WindSpeed10mCell` ($\sqrt{\mathrm{So\_duu10n}}$) |

### Exported (`o2x`)

| Coupler field | Units | Source / notes |
| --- | --- | --- |
| `So_t` | $\mathrm{K}$ | Interval-mean surface potential temperature (`AvgSfcPotTemp + TkFrz`) |
| `So_s` | $\mathrm{psu}$ | Interval-mean surface Practical Salinity converted from `AvgSfcSalinity` via `Eos::SalinityConv`, clamped at zero (see [EOS](EOS.md)) |
| `So_u`, `So_v` | $\mathrm{m\ s^{-1}}$ | Cell-center reconstruction of `AvgSfcNormalVelocity` |
| `So_ssh` | $\mathrm{m}$ | Instantaneous `VertCoord::SshCell` |
| `So_dhdx`, `So_dhdy` | $\mathrm{m\ m^{-1}}$ | Cell-center reconstruction of `AvgSfcSshGrad` |
| `Faoo_h2otemp` | $\mathrm{W\ m^{-2}}$ | Interval-mean `AvgExtraEnergy` |
| `Fioo_q` | $\mathrm{W\ m^{-2}}$ | Melt potential computed at export (0 if frazil disabled or forming) |
| `Fioo_frazilm`, `Fioo_frazils` | $\mathrm{kg\ m^{-2}\ s^{-1}}$ | Interval-mean `AvgFrazilMassFlux`, `AvgFrazilSaltFlux` |
| `Fioo_frazilh` | $\mathrm{W\ m^{-2}}$ | Interval-mean `AvgFrazilEnergyFlux` |

## Coupled energy/heat correction (aka energy fixer)

The export field `Faoo_h2otemp` carries the extra energy flux associated with
freshwater mass exchange, in W m$^{-2}$. It communicates the energy already
included in the ocean's surface heat budget so that the coupled system can
account for the corresponding energy as an atmospheric adjustment. It is not an
additional ocean temperature tendency or a total heat-flux export.

The instantaneous field is owned by
`Forcing::TracerForcing.ExtraEnergyCell`. Its calculation, physical assumptions,
and reset behavior are described in the
[forcing guide](#omega-dev-forcing-extra-energy).

## Frazil Sign Conventions

Frazil exports follow the existing MPAS-O / E3SM convention:

| Coupler field | Units | Positive direction | Description |
| --- | --- | --- | --- |
| `Fioo_frazilm` | $\mathrm{kg\ m^{-2}\ s^{-1}}$ | Out of ocean | Frazil mass flux |
| `Fioo_frazils` | $\mathrm{kg\ m^{-2}\ s^{-1}}$ | Out of ocean | Frazil salt flux |
| `Fioo_frazilh` | $\mathrm{W\ m^{-2}}$ | Into ocean | Heat flux from frazil formation |

These mass and salt flux signs are an exception to the standard coupler
convention used by other components. Omega adopts this inverse convention
to interface with existing E3SM coupling plumbing. Standardizing this across
E3SM is tracked in [E3SM-Project/E3SM#8928](https://github.com/E3SM-Project/E3SM/issues/8928).

Because newly formed frazil has negative enthalpy, extracting frazil increases
ocean heat energy. `Fioo_frazilh` is exported as this positive-into-ocean heat
flux, which sea ice uses to reconstruct negative ice enthalpy.

`Fioo_q` ($\mathrm{W\ m^{-2}}$) is separate, nonpositive melt potential. It is
set to zero when frazil is exported; otherwise it represents energy available
at the surface to melt ice. Note that this is not an energy flux passed to the sea ice model, only an indicator of the ocean state. After melting, the energy required for melting is passed to the ocean via the separate `Fioi_melth` coupling channel.

## Removal of surface coupling objects

To erase a specific named instance use `erase`:
```c++
OMEGA::SfcCoupling::erase(Name);
```
To clear all instances do:
```c++
OMEGA::SfcCoupling::clear();
```
Destroying a `SfcCoupling` instance automatically detaches its `CouplingAlarm`
from the `TimeStepper` clock.
