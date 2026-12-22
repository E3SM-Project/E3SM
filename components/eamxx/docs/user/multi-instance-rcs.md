# Multi-instance and NBFB testing capabilities

For NBFB testing, we utilize a "System Test" called `RCS`
which stands for Reproducible Climate Statistics. The premise
of RCS is comparing the statistics of two (potentially differing)
populations to determine if they are statistically identical.
To enable RCS, we utilize CIME's multi-instance capability.

## Multi-instance

A given case can be made to house a number of instances
by modifying the `NINST` variable. For a given component `CMP`,
active or not, `NINST_CMP` can be set to a value greater than 1.
After CIME's setup operation (`case.setup`), `CMP` will have
`NINST_CMP` instances of itself available, with their own runtime
options that can be changed.

For the `scream` component, the support is incomplete because
of the departure from the convention of `user_nl_scream` to
utilize a more readable YAML-based configuration. As a result,
the configuration of `NINST_ATM` when `ATM` is `scream`, the user
must replicate `NINST_ATM` copies of `data/scream_input.yaml` with
`data/scream_input.yaml_0001` where the last digits represent the
number of instances (with added leading zeros). With the new input
files, the users can change each individual file's content so that
ensemble member `_0001` reflects a user-specified configuration.

Beyond `NINST`, the user can also choose to utilize the multi-driver
capability. If `MULTI_DRIVER` is `FALSE` (default), then all instances
will be launched from the same coupler instance, which can be problematic
and can result in out-of-memory errors. Instead, the user can set
`MULTI_DRIVER` to `TRUE` which will result in a coupler instance
for each `NINST`.

## RCS testing

The Reproducible Climate Statistics (RCS) test compares a baseline ensemble
with a test ensemble to check that a not-bit-for-bit (NBFB) change leaves the
climate statistically unchanged. Each ensemble is a set of perturbed instances
run with CIME's multi-instance capability.

### Test designs

The design is set by the `design` entry of `RCS_DEFAULTS` in
`components/eamxx/cime_config/SystemTests/rcs.py`. The test always runs with
the settings in that dictionary; to change the design or any other setting,
edit it there. The run length is part of the design, so RCS refuses a run
length option (`_L`) in the test name. A baseline made with one design cannot
be compared against the other; RCS stops with a design mismatch message, and
the baseline has to be regenerated.

#### Seasonal design (default)

Each member is run twice, once from January 1 and once from July 1, for
40 days each, with output written as 10-day means. The first 10-day chunk is
discarded as spin-up and the remaining three are averaged, which gives one
value per member, season, variable and region. Across members these values
are independent draws from one distribution, which is what the statistical
tests assume. (Pooling member-months from a year-long run mixes twelve
seasonal distributions into one sample.)

Every combination of season, variable, region and test is one sub-test, and
one multiple-testing correction is applied across the whole family. The test
passes only if no sub-test is rejected.

The `RCS_DEFAULTS` entries for this design are:

- `start_months` (default `[1, 7]`), `start_day` (default `1`)
- `run_days` (default `40`), `discard_days` (default `10`),
  `avg_chunk_days` (default `10`); `run_days` and `discard_days` must be
  multiples of `avg_chunk_days`
- `tests` (default `["ks", "ttest"]`): the two-sample tests run on every
  sample, here K-S and Welch's t-test
- `alpha` (default `0.01`): the family-wide significance level
- `correction` (default `fdr`): `bonferroni`, `fdr` (Benjamini-Hochberg),
  `by` (Benjamini-Yekutieli) or `none`. When every null hypothesis is true,
  as for an NBFB change that leaves the climate alone, BH controls the
  chance of any false rejection at `alpha` (under independence or positive
  dependence between sub-tests), the same as Bonferroni, while
  keeping more power when some differences are real.
- `max_failed` (default `0`): rejected sub-tests tolerated before failing

The July runs start from July 1 atmosphere initial conditions where
`namelist_defaults_eamxx.xml` has a July 1 entry (currently ne4np4 and
ne30np4 at L128v4); elsewhere they use the January file. Land initial
conditions are not yet month-specific.

#### Monthly design

This is the original design: one 12-month run per member, written as monthly
means, compared with `run_stats_comparison` using the `allmean` analysis
described below (one time-mean per member). Its `RCS_DEFAULTS` entries are
`monthly_months` (default `12`), `monthly_test` (default `ks`) and
`monthly_correction` (default `bonferroni`; `bonferroni`, `fdr` or `none`,
since this path has no BY correction).

To switch back to it, set `"design": "monthly"` in `RCS_DEFAULTS`, and
optionally `"regions": [["global", -90, 90]]` and `"seed_scheme": "index"`
for the original global means and seeds.

#### Regions

Both designs average each variable over the regions in the `regions` entry
and test each region separately, so a change that cancels in the global mean
(for example a warming in one hemisphere's midlatitudes and a cooling in the
other's) is still detected. The default regions are the globe plus five
latitude bands: 90S-60S, 60S-30S, 30S-30N, 30N-60N and 60N-90N. A band includes
its southern edge and excludes its northern edge, except that the band ending
at 90N includes the pole. Regional means are area-weighted, and columns where a
field is missing (for example below ground) drop out of both the numerator and
the denominator. Fields ending in `_at_1000hPa` are left out when any band
narrower than the globe is requested, because they can be entirely missing in
a band. Set `regions` to `[["global", -90, 90]]` for global means only.

#### Seeds

With the default `seed_scheme` of `hashed`, each member's perturbation seed
is derived from the source commit, the role of the run (baseline or test), the
season and the member number, so the baseline and test ensembles never share a
seed, even when built from the same commit. Seeds are kept below 2^30 to leave
room for the column and level offsets EAMxx adds to them. The seeds used are
written to `rcs_seeds.json` in the run directory and copied with the baseline.
The legacy `index` scheme gives member `i` the seed `i` in every run.

### Available Statistical Tests

RCS provides a comprehensive suite of 11 two-sample statistical tests organized
into three categories; all tests are implemented in SciPy's stats module
([SciPy stats](https://docs.scipy.org/doc/scipy/reference/stats.html)).

#### Distribution Tests (Compare Entire Distributions)

These tests assess whether two samples come from the same probability distribution:

##### `ks` - Kolmogorov-Smirnov (default)

- Sensitivity: Moderate
- Best for: General-purpose distribution comparison
- Assumption: Continuous distributions
- **Use this for routine testing**

##### `ad` - Anderson-Darling

- Sensitivity: High (especially in distribution tails)
- Best for: Detecting subtle distributional differences
- Assumption: Continuous distributions
- Note: Uses stricter alpha (0.001) due to high sensitivity
- **Use this for sensitivity analysis**

##### `cvm` - Cramér-von Mises

- Sensitivity: Moderate to High
- Best for: Overall distribution comparison with tail sensitivity
- Assumption: Continuous distributions

##### `epps` - Epps-Singleton

- Sensitivity: Moderate
- Best for: Detecting differences in both mean AND variance
- Assumption: Works well for non-normal distributions

##### `energy` - Energy Distance

- Sensitivity: High
- Best for: Detecting any type of distributional difference
- Assumption: None (distribution-free)
- Note: Computationally intensive, uses permutation testing

#### Location Tests (Compare Means/Medians)

These tests focus on differences in central tendency:

##### `mw` - Mann-Whitney U Test

- Sensitivity: Moderate
- Best for: Comparing medians of non-normal distributions
- Assumption: None (non-parametric)
- **Use when distributions may be non-normal**

##### `ttest` - Welch's t-test

- Sensitivity: Moderate to High
- Best for: Comparing means of approximately normal distributions
- Assumption: Approximately normal distributions (robust to violations)

##### `brunner` - Brunner-Munzel

- Sensitivity: Moderate to High
- Best for: Robust alternative to t-test for ordinal data
- Assumption: None (non-parametric)

#### Scale Tests (Compare Variances/Spread)

These tests focus on differences in variability:

##### `levene` - Levene's Test

- Sensitivity: Moderate
- Best for: Testing equality of variances
- Assumption: Robust to non-normality

##### `ansari` - Ansari-Bradley

- Sensitivity: Moderate
- Best for: Non-parametric scale comparison
- Assumption: Samples differ primarily in scale, not location

##### `mood` - Mood's Test

- Sensitivity: Moderate
- Best for: Non-parametric dispersion comparison
- Assumption: None (distribution-free)

### Analysis modes of the monthly design

`run_stats_comparison`, used by the monthly design and by `rcs_stats.py` on
the command line, supports three analysis modes:

#### All-mean analysis (Default, Recommended)

This mode computes area-weighted spatial means at each timestep, then
performs a mean over the dataset's time dimension. A single statistical test
per variable and region compares the distributions of these means across all instances.

**Procedure:**

1. For each instance in each ensemble:
   - Variables with vertical dimensions (lev/ilev) are averaged vertically
   - Compute spatial mean at each timestep using grid cell areas as weights
2. Average all timesteps for each instance
3. Remove NaN values from both distributions
4. Perform selected statistical test comparing the two distributions
5. Variable fails if p-value < α (default: 0.01, or 0.001 for Anderson-Darling)

**Characteristics:**

- Sensitive to global systematic biases
- Single test per variable (more conservative, reduces multiple testing issues)
- Requires area weights for proper spatial averaging
- Handles NaN values from land/ocean masks gracefully
- **Recommended for most use cases**

#### Spatiotemporal Analysis (Alternative)

This mode computes area-weighted global spatial means at each timestep, then
performs a single statistical test per variable comparing the distributions of
these global means across all instances and timesteps.

**Procedure:**

1. For each instance in each ensemble:
   - Variables with vertical dimensions (lev/ilev) are averaged vertically
   - Compute spatial mean at each timestep using grid cell areas as weights
2. Concatenate all timesteps from all instances
3. Remove NaN values from both distributions
4. Perform selected statistical test comparing the two distributions
5. Variable fails if p-value < α (default: 0.01, or 0.001 for Anderson-Darling)

**Characteristics:**

- Sensitive to global systematic biases
- Single test per variable (more conservative, reduces multiple testing issues)
- Requires area weights for proper spatial averaging
- Handles NaN values from land/ocean masks gracefully

#### Temporal Analysis (Alternative)

This mode computes temporal means at each spatial column, then performs
per-column statistical tests comparing the distributions across instances.

**Procedure:**

1. For each instance in each ensemble:
   - Variables with vertical dimensions are averaged vertically
   - Compute temporal mean at each spatial column
2. For each column, perform selected statistical test comparing distributions
3. Apply multiple testing correction (Bonferroni or FDR) across all columns
4. Variable fails if more than CRITICAL_FRACTION (default: 0.1%) of columns reject

**Characteristics:**

- Detects spatially-localized differences
- More tests per variable (requires multiple testing correction)
- Can identify regional changes that global averages might miss
- **Use for detecting localized numerical changes**

### Configuration Parameters

The parameters below apply to `run_stats_comparison()`, used by the monthly
design, and can be adjusted via command-line arguments when running
`rcs_stats.py` standalone with `--design monthly`. Within the system test, the monthly design takes
its test, correction and failure threshold from `RCS_DEFAULTS`. Parameters
control test sensitivity, multiple testing corrections, and failure thresholds.

#### Core Statistical Parameters

##### `--alpha` (default: 0.01 for most tests, 0.001 for Anderson-Darling)

- Significance level for hypothesis tests
- Lower values make tests stricter (fewer false positives)
- Higher values increase power (fewer false negatives)
- Example: `--alpha 0.001` for very strict testing

##### `--test_type` (default: `ks`)

- Statistical test identifier
- Distribution tests: `ks`, `ad`, `cvm`, `epps`, `energy`
- Location tests: `mw`, `ttest`, `brunner`
- Scale tests: `levene`, `ansari`, `mood`
- Example: `--test_type ad` for high sensitivity

##### `--analysis_type` (default: `allmean`)

- Analysis mode for data aggregation
- `allmean`: Area-weighted global time means (recommended)
- `spatiotemporal`: Area-weighted global means, all time steps, pooled
- `temporal`: Per-column temporal means
- Example: `--analysis_type temporal` for localized detection

#### Multiple Testing Correction

When testing hundreds of variables simultaneously, the chance of false positives
increases. Multiple testing corrections adjust significance thresholds to control
error rates across all tests.

##### `--correction_method` (default: `bonferroni`)

Method for correcting multiple comparisons.
Example: `--correction_method bonferroni`

###### `bonferroni`: Conservative, controls family-wise error rate (FWER)

- Divides alpha by number of tests
- Use for: Strict validation, production BFB testing
- Guarantees overall false positive rate ≤ alpha

###### `fdr`: False Discovery Rate (Benjamini-Hochberg procedure)

- Controls expected proportion of false discoveries
- Less conservative than Bonferroni, better power
- Use for: Exploratory analysis, detecting subtle changes
- Allows more true positives while controlling false positives

###### `none`: No correction applied

- Use for: Single variable analysis, pre-screened tests
- Caution: High false positive rate with many tests

#### Failure Thresholds

##### `--critical_fraction` (default: 0.001)

- Maximum fraction of failed sub-tests per variable
- Only used in temporal analysis (per-column tests)
- Variable fails if more than this fraction of columns reject null hypothesis
- Range: 0.0 to 1.0
- Example: `--critical_fraction 0.01` allows 1% of columns to fail

##### `--max_failed_vars` (default: 0)

- Maximum number of variables allowed to fail before overall test fails
- Overall test status = FAIL if failed_vars > max_failed_vars
- Use 0 for strict BFB testing (no failures allowed)
- Use higher values for regression testing or exploratory work
- Example: `--max_failed_vars 5` allows up to 5 variable failures

#### Effect Size Filtering

##### `--magnitude_threshold` (default: None)

- Minimum relative difference to consider significant
- Requires BOTH statistical significance (p < alpha) AND practical
  significance (relative difference > threshold)
- Computed as: |mean1 - mean2| / ((|mean1| + |mean2|) / 2)
- Range: 0.0 to 1.0 (e.g., 0.01 = 1% difference)
- Use to filter out statistically significant but tiny differences
- Example: `--magnitude_threshold 0.01` requires >1% mean difference

### Variable Selection

The test automatically identifies suitable variables based on:

- Must have `time` dimension
- Must have spatial dimensions (`ncol`)
- Must not be coordinate variables (time, lat, lon, lev, etc.)
- Monthly design: must not be entirely NaN or constant-valued in the first
  run member. Fields found only in other members, or only in the baseline,
  are still tested, so a field missing from a member is caught.

This ensures all physically meaningful prognostic and diagnostic variables
are tested without manual specification.

### Missing Data and Validity Checks

All means use `nanmean`/`nansum`, and spatial means account for partial
land/ocean masks. Beyond that, RCS fails rather than passes when it cannot
compare like with like:

- A sub-test is invalid, and the test fails, if either side has fewer than
  two finite values, the test returns a non-finite p-value, or the field is
  missing or unreadable on one side. Invalid sub-tests are left out of the
  multiple-testing correction and listed in the report.
- A field written by some members but not others fails the test.
- Seasonal design: a sample present in only the run or only the baseline,
  or an expected member with no output (the run checked against
  `NINST_ATM`, the baseline against its `rcs_seeds.json`), fails the test.
  The two ensembles may have different sizes.
- Seasonal design: every member on both sides must have
  `run_days / avg_chunk_days` evenly spaced averaging snapshots with the
  same times, time units (which hold the start date) and calendar. A missing
  chunk, or a baseline made with another run length, cadence or start date,
  fails the test.
- A sub-test with no finite values on either side (for example a field that
  is entirely missing in one band for every member) is left out and reported,
  not failed.
- An empty family, where no sub-tests ran at all, fails the test.

### Identical and Roundoff-Identical Samples

Two cases skip the statistical test and pass the sub-test with p = 1:

- The two samples are exactly equal ("Samples identical").
- The samples differ only by roundoff ("Samples identical to within
  roundoff"): the spread of all values from both ensembles together is at
  most `ROUNDOFF_RTOL` (1e-6) times their largest magnitude. Without this, a
  field with no member spread, such as a constant global mean, could fail
  K-S on roundoff alone. 1e-6 is about 8 times single-precision epsilon, and
  the tolerance is relative, so small fields such as tracers near 1e-10 are
  still tested. These sub-tests are listed in a NOTE in the test log.

Before each run, RCS deletes history files matching its own output pattern
that an earlier run left in the run directory, and baseline generation
replaces the matching files in the baseline directory, so stale output is
never mixed into a sample.

### Output

Both designs append a report to the CIME test log. The seasonal design lists
its configuration, the ensembles, any data-check errors, the rejected
sub-tests with their raw and adjusted p-values, and the overall decision, and
writes `rcs_seasonal_results.json` to the run directory with every sub-test.
The rest of this section describes the monthly design's output.

The monthly design produces comprehensive diagnostic information:

#### Console output: Summary with configuration details and test results

- Test type, analysis mode, and all configuration parameters
- Alpha level, correction method, and failure thresholds
- Number of instances and variables tested
- Summary counts of passed/failed variables

It also offers detailed statistics for failed variables including:

- Sample sizes and descriptive statistics (mean, std, median, quartiles)
- Mean differences (absolute and percentage)
- Standard deviation ratios
- Human-readable reasons for pass/fail decisions
- Correction method effects (if applicable)

#### Test log: Detailed comments appended to CIME test status

#### JSON file (`{test_type}_test_results.json`): Complete structured results

##### configuration: All parameters used for the test

- `alpha`: Significance level
- `correction_method`: Multiple testing correction method
- `critical_fraction`: Failure threshold for sub-tests
- `max_failed_vars`: Maximum allowed variable failures
- `magnitude_threshold`: Effect size threshold (if set)

##### summary: Overall test results

- `passed`: Number of variables that passed
- `failed`: Number of variables that failed
- `total`: Total number of variables tested
- `invalid`: Number of sub-tests that could not be compared
- `empty`: Number of sub-tests with no finite values on either side
- `test_status`: Overall PASS/FAIL status

##### details: Per-variable comprehensive statistics

- Test statistic and p-value
- Sample1/Sample2 descriptive statistics (n, mean, median, std, min, max, quartiles)
- Differences (mean_diff, mean_diff_pct, median_diff, std_ratio)
- Hypothesis result (PASS/FAIL) with explanation
- Correction metadata (corrected_alpha, fdr_critical_value, correction_method)

##### failed_variables: List of variable names that failed

##### passed_variables: List of variable names that passed

### Running RCS Tests

#### Within CIME System Test Framework

In order to run RCS as a CIME system test, you must request multiple instances.
This can be achieved by adjusting runtime settings as discussed above.
Or if using the `RCS` "System Test", you can simply append the name
of the test with `_N#` (same driver) or `_C#` (multiple drivers).

The user must also enable a perturbation across instances.
A simple addition to `scream` configuration to perturb the initial
condition file (e.g., initial_conditions::perturbed_fields="T_mid")
should suffice. The RCS test then gives each instance its own seed (see
"Seeds" above), so each follows a different trajectory.

For convenience, there exists a "testmod" that can enable the perturbation for
the user and can set an averaged output stream that the RCS test will
copy across instances. RCS sets the averaging frequency for the seasonal
design itself. With CIME's create_test, the following is recommended:

```shell
./cime/scripts/create_test RCS_P4_C4.$RES.$COMPSET.$MACH.eamxx-perturb
```

where `RCS_P4_C4` will result in 4 multi-driver instances all using a pelayout
of 4, and will use the eamxx-perturb testmod as a helper in the setup phase.
The rest of the options ($RES, $COMPSET, $MACH) should be familiar to users.

#### Standalone Command-Line Usage

The statistical comparison can also be run independently from the command line
for custom analysis or debugging. This is useful for:

- Testing different statistical methods on existing data
- Adjusting significance thresholds without re-running simulations
- Analyzing archived test results
- Developing and validating new test configurations

On the command line `--design` defaults to `seasonal`, the same as the
system test. The options for `run_stats_comparison()` (`--test_type`,
`--analysis_type`, `--critical_fraction`, `--magnitude_threshold` and the
file patterns) apply with `--design monthly`.

**Basic Usage:**

```text
# Default: seasonal design, K-S and Welch's t-test with FDR correction
rcs_stats.py /run/dir /base/dir
```

```text
# Seasonal design with the system test's chunk-count check
rcs_stats.py /run/dir /base/dir \
    --n_chunks 4
```

```text
# Monthly design, Kolmogorov-Smirnov test with "allmean" analysis
rcs_stats.py /run/dir /base/dir \
    --design monthly
```

```text
# Specify different statistical test
rcs_stats.py /run/dir /base/dir \
    --design monthly \
    --test_type ad
```

```text
# Use temporal analysis instead of allmean
rcs_stats.py /run/dir /base/dir \
    --design monthly \
    --analysis_type temporal
```

```text
# Custom significance level
rcs_stats.py /run/dir /base/dir \
    --design monthly \
    --test_type ks --alpha 0.001
```

```text
# Combine options
rcs_stats.py /run/dir /base/dir \
    --design monthly \
    --test_type mw --analysis_type temporal --alpha 0.005
```

**Available Options:**

- `run_dir`: Directory containing current run ensemble output files
- `base_dir`: Directory containing baseline ensemble output files

**Design and Regions:**

`--design`: `seasonal` (default) or `monthly`

`--regions`: `bands` (default; global plus five latitude bands) or `global`

**Seasonal Design Options:**

`--season_tags`: Comma-separated season tags (default: `m01,m07`)

`--n_discard`: Averaging snapshots discarded as spin-up per run (default: 1)

`--n_chunks`: Averaging snapshots each member must have, spin-up included
(default: not checked; the system test passes `run_days / avg_chunk_days`)

`--tests`: Comma-separated tests (default: `ks,ttest`)

`--seasonal_file_pattern`: File pattern with `{tag}` and `????` placeholders
(default: `*.scream_{tag}_????.h.AVERAGE.*.nc`)

**Statistical Test Selection (monthly design):**

`--test_type`: Statistical test identifier (default: `ks`)

- Distribution tests: `ks`, `ad`, `cvm`, `epps`, `energy`
- Location tests: `mw`, `ttest`, `brunner`
- Scale tests: `levene`, `ansari`, `mood`

`--analysis_type`: Analysis mode (default: `allmean`)

- `allmean`: Area-weighted global, time means
- `spatiotemporal`: Area-weighted global means, all time steps pooled
- `temporal`: Per-column temporal means

`--alpha`: Significance level (default: 0.01, or 0.001 for AD)

**Multiple Testing Correction:**

`--correction_method`: Correction method (default: `bonferroni` for the
monthly design, `fdr` for the seasonal design)

- `bonferroni`: Conservative, controls family-wise error rate
- `fdr`: False Discovery Rate (Benjamini-Hochberg), less conservative
- `by`: Benjamini-Yekutieli, seasonal design only
- `none`: No correction applied

`--critical_fraction`: Fraction of sub-tests allowed to fail (default: 0.001)

**Failure Thresholds:**

`--max_failed_vars`: Maximum variables allowed to fail (default: 0)
`--magnitude_threshold`: Minimum relative difference threshold (default: None)

**File Pattern Customization:**

`--run_file_pattern`: File pattern for run ensemble files
(default: `*.scream_????.h.AVERAGE.*.nc`)

- Use `????` as placeholder for 4-digit instance number
- Supports wildcards (`*`) for flexible matching

`--base_file_pattern`: File pattern for baseline ensemble files
(default: `*.scream_????.h.AVERAGE.*.nc`)

- Use `????` as placeholder for 4-digit instance number
- Supports wildcards (`*`) for flexible matching

**Complete Examples:**

```text
# Basic usage with defaults (seasonal design)
rcs_stats.py /run/dir /base/dir
```

```text
# High-sensitivity Anderson-Darling test
rcs_stats.py /run/dir /base/dir \
    --design monthly \
    --test_type ad
```

```text
# Use FDR correction for better power
rcs_stats.py /run/dir /base/dir \
    --design monthly \
    --test_type ks \
    --correction_method fdr \
    --alpha 0.05
```

```text
# Combine multiple options for custom analysis
rcs_stats.py /run/dir /base/dir \
    --design monthly \
    --test_type mw \
    --analysis_type temporal \
    --correction_method fdr \
    --alpha 0.01 \
    --max_failed_vars 3
```

```text
# Require practical significance (>1% difference)
rcs_stats.py /run/dir /base/dir \
    --design monthly \
    --test_type ks \
    --magnitude_threshold 0.01 \
    --correction_method none
```

```text
# Exploratory analysis with relaxed thresholds
rcs_stats.py /run/dir /base/dir \
    --design monthly \
    --test_type energy \
    --alpha 0.05 \
    --correction_method fdr \
    --max_failed_vars 10
```

```text
# Compare ensembles with different output formats
rcs_stats.py /run/dir /base/dir \
    --design monthly \
    --run_file_pattern "*.eam_????.h0.*.nc" \
    --base_file_pattern "*.scream_????.h.AVERAGE.*.nc"
```

```text
# Custom instance number patterns
rcs_stats.py /run/dir /base/dir \
    --design monthly \
    --run_file_pattern "output.????.nc" \
    --base_file_pattern "baseline.????.nc"
```

**Getting Help:**

```text
python rcs_stats.py --help
```

This displays complete documentation including all available tests with
descriptions, usage examples, and parameter explanations.
