# ELM User's Guide

This User's Guide describes how to set up and run ELM.

## Steps to build and run ELM

A step-by-step instruction on how to run fully coupled E3SM can be found [here](https://acme-climate.atlassian.net/wiki/spaces/DOC/pages/2309226536). Here we describe running ELM driven by atmospheric forcings provided via the data atmosphere (DATM) model for configurations that are used in the E3SM water cycle v3 campaign.

The water cycle campaigns of E3SM v1 and v2 used ELM's satellite phenology mode (SP-mode) in which a prescribed leaf area index is used in ELM. However, the E3SM v3 water cycle campaign uses an interactive phenology by including an active biogeochemistry (BGC) cycle in ELM. Additionally, a parameterization of sub-grid topographical effects on solar radiation is included within ELM.

### Scientifically supported compsets

The land-only compsets are referred to as "I"-compset and are supported for the following time periods: pre-industrial (1850) and historical transient (20TR). Additionally, multiple atmospheric forcing datasets can be used to drive the ELM simulations. The supported compsets are:

1. `I1850GSWCNPRDCTCBCTOP`: Pre-industrial ELM simulation using atmospheric forcings from GSWP3 reanalysis dataset
2. `I20TRGSWCNPRDCTCBCTOP`: Historical ELM simulation using GSWP atmospheric forcings with time varying greenhouse gas forcing and land use, land cover dataset (year 1850-2014).

The E3SM coupler output forcings are most commonly used as an offline land model spinup step, in preparation for a fully-coupled E3SM experiment.

### Supported grid

The `r05_r05` is the supported grid resolution for performing offline ELM simulation.

## Customizing runs

Few useful changes to `user_nl_elm`

### Changing monthly output file

ELM by default outputs monthly history file in `*elm.h0.**.nc` files
that include many variables (>200). At times, many of the default output
variables may not be of interest, thus one could remove all default variables
(via `hist_empty_htapes`) and only include select variables (via `hist_fincl1`)
to the monthly history files by

```fortran
   &elm_inparm
     hist_empty_htapes = .true.
     hist_fincl1 = 'TG', 'TV', 'FSA'
   /
```

#### Saving additional output files

ELM can output additional history files (such as `*elm.h1.*.nc`, `*elm.h2.*.nc`)
that have different temporal averaging (e.g. daily, hourly, every model timestep) via
`hist_nhtfrq` where

- `-24` corresponds to daily average
- `-1` corresponds to hourly average
- `0` corresponds to monthly average
- `1` corresponds to each model time step

The number of time slices in these additional files can be controlled
vai `hist_mfilt`.

```fortran
   &elm_inparm
     hist_fincl2 = 'TG'
     hist_fincl3 = 'TV'
     hist_fincl4 = 'TG', 'TV', 'FSA'
     hist_nhtfrq = 0, -24, -1, 1
     hist_mfilt  = 12, 30, 24, 48
   /
```

Using the above-mentioned settings:

- Each `*.elm.h1.*.nc` will include 30 daily average values of `TG`
- Each `*.elm.h2.*.nc` will include 24 hourly average values of `TV`
- Each `*.elm.h3.*.nc` will include 48 values of `TG`, `TV`, and `FSA` at
  each model time step, which is typically is 30 min.

## Running with FATES

[FATES](fates.md) can be run in various modes with ELM through the use of namelist settings.
The [FATES User's Guide section on namelist options](https://fates-users-guide.readthedocs.io/en/latest/user/Namelist-Options-and-Run-Time-Modes.html)
provides guidance on enabling these different FATES run modes.

## Create land surface dataset

A new surface dataset for ELM is generated using `mksurfdata_map` and the notes about it are available [here](surface_dataset.md)

## Core topounit crop configurations

The core topounit (TGU) implementation provides topounit-local state,
area-weighted averaging, dynamic-subgrid C/N/P and isotope bookkeeping,
restart persistence, and atmospheric forcing. The following GSWP3 crop
configurations combine it with TOP radiation, plant hydraulics and irrigation:

| Alias | Period |
|---|---|
| `I1850GSWCNPRDCTCBCTOPPHSWFMCROPTGU` | Preindustrial control |
| `I20TRGSWCNPRDCTCBCTOPPHSWFMCROPTGU` | Historical transient |

The existing TOP crop aliases without the `TGU` suffix remain available,
including their water-cycle forcing variants. TGU cases require compatible
surface and land-use inputs, rather than just a different compset name.
The r05 TGU use cases select:

- `lnd/clm2/surfdata_map/surfdata_0.5x0.5_50pfts_20250528_tgus.nc`
- For transient cases,
  `lnd/clm2/surfdata_map/landuse.timeseries_0.5x0.5_hist_50pfts_simyr1850-2015_c260205_tgus.nc`

These names are relative to `DIN_LOC_ROOT`. Check availability and scientific
suitability at the intended site; matching headers alone do not validate a
simulation. Multi-TGU surface inputs must contain a `topounit` dimension,
valid `topoPerGrid` counts, `TopounitFracArea`, `TopounitAveElv`,
`MaxTopounitElv` and `TOPO2`. Positive-area units need finite, nonmissing
properties, and their area fractions must sum to one. Land-use PFT, crop and
harvest arrays must use compatible topounit slots. Surface fraction checks use
`topoPerGrid` to identify active slots and reject nonfinite, negative or
unnormalized active fractions. Inactive slots are zeroed in memory before
preprocessing; their input padding may contain fill values or NaNs. Ordinary files without
a topounit dimension retain the single-TGU fallback and legacy harvest reader.

The new TGU integration testmods cold-start ELM (`finidat = ''`); they do not
reuse a non-TGU spinup restart. For production runs, select initial conditions
consistent with the surface, PFT/crop, topounit and simulation-year metadata.
The TGU testmods leave consistency checks enabled.

Core restart files preserve gridcell/topounit seed C/N/P and isotope pools.
Missing fields may be initialized for a startup run, but are errors in a
continuation/branch restart where the state is required. Restart compatibility
and conservation should be checked with the intended transient datasets.

FATES HLM harvest selects each column's parent topounit; the current gridcell
LUH input contract is retained. Multi-TGU GCAM harvest allocation requires an
explicit redistribution policy and is rejected rather than silently applying
all harvest to slot 1.

The separate topounit runoff generation and runoff-output feature is not
included here. Existing gridcell runoff, MOSART coupling and irrigation
oversupply handling remain in use.

Compiled regression runners are in `components/elm/test/dyn_subgrid/`.
They exercise production routines with serial adapters and do not replace
full CIME/MPI/PIO builds, exact-restart tests or decomposition tests. Run the
NetCDF-backed tests with compatible `FC` and `NF_CONFIG` settings.

## Generate land initial condition

Initial ELM condition can be generated using `interpinic` and the notes about it are available [here](interpinic.md).
