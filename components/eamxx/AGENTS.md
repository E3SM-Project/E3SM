<!-- markdownlint-disable -->
# EAMxx (SCREAM) Agent Guide

Guidance for AI agents working in EAMxx: standalone testing, which does NOT
require a supported HPC machine, and a growing list of coding conventions.

## Standalone Testing

### One-Time Environment Setup

Run the setup script from the repository root:
```bash
source components/eamxx/scripts/setup-copilot-env.sh
```

This script handles everything: installing system packages (apt-get on Debian/Ubuntu,
with spack as fallback), Python packages, and git submodules. It uses `sudo -E` to
preserve proxy environment variables. If SSH is unavailable (common in CI containers),
it automatically switches to HTTPS for GitHub.

If the setup script does not work for your environment, install these manually:
- **System packages:** gfortran, gcc, g++, cmake, make, MPI (openmpi), netcdf-c,
  netcdf-fortran, pnetcdf, boost, yaml-cpp, blas/lapack, hdf5, perl, libcurl, zlib
- **Python packages:** `pip install psutil pyyaml netCDF4 packaging`
- **Git submodules:**
  ```bash
  git submodule update --init --recursive \
      externals/ekat externals/scorpio externals/mam4xx externals/haero \
      components/eam/src/physics/cosp2/external \
      components/eam/src/physics/rrtmgp/external
  git submodule update --init cime
  cd cime && git submodule update --init CIME/non_py/cprnc && cd ..
  ```
- **Environment variable:** `export SCREAM_INPUT_ROOT=$HOME/e3sm-inputdata && mkdir -p $SCREAM_INPUT_ROOT`

### One-Time Configure

Run configure ONCE from the `components/eamxx` directory:
```bash
cd components/eamxx
./scripts/test-all-eamxx -m copilot-testing -t dbg --config-only
```

The default build type is `dbg` (debug with bounds checking). Choose a different
type based on the issue:
- `-t dbg` -- debug with bounds checking (default, catches most bugs)
- `-t sp` -- single-precision debug (for single-precision bugs)
- `-t opt` -- optimized/release build (for release-mode or performance bugs)
- `-t fpe` -- floating-point exception checking (for NaN/Inf issues)

If input data download fails (e.g., `web.lcrc.anl.gov` is unreachable), create
empty placeholder files. Configure only checks that the files exist; the actual data
is only needed when running tests that use it.

### Incremental Build and Test

After each code change, go directly to the build directory and run make/ctest:
```bash
cd components/eamxx/ctest-build/copilot-testing/full_debug
make -j$(nproc)
ctest -j$(nproc)                   # run all tests
ctest -R <test_name_regex>         # run specific test(s)
ctest --rerun-failed               # rerun only failed tests
```

Build type to directory name mapping:
| Flag | Directory name |
|------|---------------|
| `-t dbg` | `full_debug` |
| `-t sp` | `full_sp_debug` |
| `-t opt` | `release` |
| `-t fpe` | `debug_nopack_fpe` |

### Reconfiguring

If you need a different build type, configure again:
```bash
cd components/eamxx
./scripts/test-all-eamxx -m copilot-testing -t sp --config-only
cd ctest-build/copilot-testing/full_sp_debug
make -j$(nproc) && ctest -j$(nproc)
```

If cmake files or build system files changed, reconfigure the existing build type:
```bash
cd components/eamxx
rm -rf ctest-build/copilot-testing/full_debug/CMake*
./scripts/test-all-eamxx -m copilot-testing -t dbg --config-only
```

## Coding Conventions

Apply these conventions when writing new code and when reviewing or auditing
existing code. In a review or audit, report each violation with its file and
line. Some code doesn't follow these conventions on purpose: the `// BFB-only:`
formulas and the exceptions listed in `docs/developer/mixing_ratios.md`. Report
those as known exceptions, not as new findings.

### Dry-air Fraction and Water Loading

Tracers (`qv`, `qc`, ...) are wet mixing ratios, per unit total mass
`pseudo_density`. With water loading on, `pseudo_density` also includes the
condensates listed in `driver_options: water_loading_condensates`, so the
dry-air fraction is `q_dry = 1 - qv - q_cond`, not `1 - qv`. See
`docs/developer/mixing_ratios.md`.

- Do not write `1 - qv` for the dry-air fraction. Compute `q_dry` with
  `compute_q_dry` (`src/share/physics/eamxx_water_loading.hpp`) and pass it to
  the `PhysicsFunctions` functions that take it: the `*_q_dry` conversions,
  `calculate_virtual_temperature(T, q_dry, qv)` and
  `calculate_dz(..., q_dry, qv, water_loading)`.
- R* involves only dry air and vapor: `R* = Rd*q_dry + Rv*qv`, with `q_dry`
  and `qv` both per unit total mass. Pass the wet `qv`, never a dry `qv`, and
  never a dry mass as `pseudo_density`.
- Look for hidden uses of `1 - qv` when porting or reviewing code, especially
  older hydrostatic physics from EAM/CAM. They assume a layer holds only dry
  air and vapor. Typical forms: virtual temperature `T*(1 + zvir*qv)`, gas
  constant `Rd + (Rv - Rd)*qv`, wet/dry conversions `q/(1 - qv)` and
  `q/(1 + qv_dry)`, dry density `rho*(1 - qv)`, dry mass `dp*(1 - qv)`. Replace
  them with the forms above, or, if changing them is out of scope, flag them
  in your summary.
- Formulas kept only so that `water_loading=false` stays bit-for-bit are
  tagged `// BFB-only: ...`. Do not copy them into new code.
- Existing exceptions (code that still uses `pseudo_density_dry`, and SHOC's
  `thv`) are listed in `docs/developer/mixing_ratios.md`.

### Pressure and Mass

Today the pressure fields (`p_mid`, `p_int`, `p_dry_mid`, `p_dry_int`) hold pi,
the hydrostatic coordinate, built from `pseudo_density`. They may become the
actual nonhydrostatic pressure, which differs from the mass above a level. Do
not rely on them being hydrostatic.

- Never use pressure fields (`p_mid`, `p_int`, `p_dry_mid`, `p_dry_int`) or
  their differences as a mass. Layer mass is `pseudo_density` (Pa).
  Column mass is the sum of `pseudo_density` over g.
- pi, the hydrostatic coordinate, is a mass even though it is in Pa. Name and
  describe it as mass, and keep "pressure" for the actual pressure.
- If you need pi, build it from `pseudo_density`:
  pi_int = p_top + cumulative sum of `pseudo_density`.
- Do not compute heights from R T dln(p_mid) or R T dln(p_int). Use
  `calculate_dz`, or ln(pi) if the scheme is written in log-pressure coordinates.
- Avoid the hybrid coefficients (`hyam`, `hybm`, `hyai`, `hybi`) in physics
  when possible, to allow more general vertical coordinates in the future.
  They give the correct pi only at the start of the physics step. Once a
  process changes the mass, the levels move and no longer match the hybrid levels.
- Call layer mass `pseudo_density` in new code, not `pdel` or `dp`.
