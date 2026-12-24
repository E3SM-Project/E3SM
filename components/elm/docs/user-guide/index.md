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

## Generate land initial condition

Initial ELM condition can be generated using `interpinic` and the notes about it are available [here](interpinic.md).

## Topounit BGC restart bookkeeping

For CN configurations, restart files include the topounit seed pools
`TOP_SEEDC`, `TOP_SEEDN`, and `TOP_SEEDP`, and the corresponding gridcell pools
`SEEDC_GRC`, `SEEDN_GRC`, and `SEEDP_GRC`. Enabled carbon isotopes have separate
`TOP_C13_SEEDC` / `TOP_C14_SEEDC` and `C13_SEEDC_GRC` / `C14_SEEDC_GRC` fields.
These cumulative pools must be restored rather than reset for exact continuation.

Continuation and branch runs require these fields. Older restart files that lack
them cannot provide exact continuation of this bookkeeping. When such a file is
used as an initial-condition file instead, missing seed pools are initialized to
zero with warnings; this is a new initialization, not an exact restart.

Bulk-carbon diagnostics `TOP_TCS_MONTH_BEGIN` and `TOP_TCS_MONTH_END` use
column-to-topounit averaging and are also saved in restart files. Their units are
carbon mass per unit topounit area. They follow the gridcell monthly diagnostic
timing: beginning storage is captured at simulation initialization on a month
boundary, and ending storage is reported at month-end timesteps; otherwise the
ending diagnostic is missing. Both topounit monthly fields are required for
continuation and branch runs. Missing initial-condition values remain missing
until calculated. These diagnostic names are registered only for bulk carbon,
not reused by isotope instances.

## Topounit surface-property initialization

Surface files with a `topounit` dimension must provide `topoPerGrid`,
`TopounitFracArea`, `TopounitAveElv`, `MaxTopounitElv`, and `TOPO2`.
Counts must be within the available surface slots; fractions must be
nonnegative and sum to one within `1e-12` over the counted slots.
Missing required fields, nonfinite values, and declared `_FillValue` or
`missing_value` entries on positive-area topounits stop initialization with
an indexed diagnostic.

`TopounitSlope` and `TopounitAspect` are optional. An absent field defaults to
zero with a warning; supplied nonnegative values are retained in the existing
surface representation without angular-unit conversion. Invalid supplied
values on positive-area topounits are rejected, not replaced by flat terrain.
Unused and zero-area slots have zero angles and gridcell elevation.

Files without a `topounit` dimension initialize one flat topounit per
gridcell, with weight one and elevation from surface `TOPO`. If `TOPO` is
absent, the existing domain topography is used with a warning (the domain
default is zero unless a land topography file was read). The corresponding
gridcell mean and maximum elevations are initialized consistently.

## Transient natural-PFT consistency

With `check_dynpft_consistency = .true.` (the default), the first time slice
of transient `PCT_NAT_PFT` must match the surface natural-PFT fractions in
every configured topounit slot of each gridcell, not just slot one.
Percentages are converted to fractions and compared with the existing
absolute tolerance of `1e-13`. Nonfinite values are rejected. Unused padding
slots beyond the gridcell's topounit count are not compared; counted slots,
including zero-area topounits, are checked. Mismatch diagnostics identify the
gridcell and the local surface topounit slot and print both PFT vectors.
The existing `check_dynpft_consistency = .false.` override remains available.

## FNM precipitation conservation

When `precip_downscaling_method = 'FNM'`, the height-rise-based rain and snow
increments are corrected using topounit gridcell-area weights, rather than an
arithmetic mean over topounits. Each phase is centered on its weighted mean and
added to the gridcell forcing. If that would make precipitation negative while
the gridcell forcing is nonnegative, the centered anomalies are scaled toward
zero only as much as necessary to keep every positive-area topounit
nonnegative. This retains the area-weighted gridcell mean while reducing FNM
contrast in those cases. The correction is applied before the temperature-based
rain/snow repartitioning; repartitioning preserves total precipitation, not
necessarily each phase separately.

Coupled, coupler-bypass, and legacy downscaling paths share this correction.
Zero-area topounits do not contribute to the mean and receive the gridcell
flux. Invalid weights or nonfinite positive-area increments stop with an
explicit diagnostic.

## ERMM precipitation conservation

When `precip_downscaling_method` selects ERMM, rain and snow are separately
corrected before temperature-based rain/snow repartitioning so their
topounit-area-weighted means equal the gridcell rain and snow forcing. The
correction centers each ERMM field on its weighted mean and adds it to the
gridcell forcing. If that would make a phase negative while its gridcell
forcing is nonnegative, the centered anomaly is scaled toward zero only as
much as necessary to keep every positive-area topounit flux nonnegative; this
preserves the weighted mean while limiting the ERMM contrast in that case.
Zero-area topounits receive the gridcell forcing and do not affect the mean.
Invalid weights or nonfinite inputs stop with an indexed diagnostic.

Coupled, coupler-bypass, and legacy downscaling paths use the same ERMM
correction. As with FNM, the later temperature-based repartitioning conserves
total precipitation, but not necessarily each phase independently.
