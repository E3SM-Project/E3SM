# Diagnostic expressions

EAMxx builds derived diagnostics from **expressions**:

```yaml
field_names:
  - q_flux := (qc+qv)*p_mid
  - cold_T  := T_mid.where(T_mid<273.15).mean('lev')
```

Expressions are parsed by [`dexpr`](https://github.com/E3SM-Project/E3SM/tree/master/share/dexpr),
the expression parser shared across E3SM components.

## Expressions must be given a name

An expression is not a usable NetCDF variable name, and `field_names` entries
are written to file verbatim. So any expression you want written must be given
a name with `:=`:

```yaml
field_names:
  - q_flux := (qc+qv)*p_mid    # good
  - (qc+qv)*p_mid              # error: "An expression must be given an output name"
```

The expression itself is recorded in the variable's `alias_of` attribute, so
the provenance stays in the file.

This applies only to what is *written*. Expressions nested inside other
expressions, and expressions in the `aliases:` section (intermediates that other
diagnostics use but that are not written), need no name of their own.

## Operators

| Operator | Meaning |
| -------- | ------- |
| `a + b`, `a - b`, `a * b`, `a / b` | element-wise arithmetic |
| `-a` | negation, shorthand for `(-1)*a` |
| `a ** p` | `a` to the power `p`, an integer, a fraction of integers (`1/3`), a decimal or a constant (`Rair/Cpair`); same as `pow(a, p)`. If `a` is a constant, `p` can be a field (e.g. `10**(diag_equiv_reflectivity/10)`), and both must be dimensionless. Both `a` and `p` can be constants (e.g. `pow(2,1/3)`, `pow(Rair/Cpair,2)`), giving a constant |
| `>`, `>=`, `<`, `<=`, `==`, `!=` | comparison, **only** inside `where(..)` |
| `( )` | grouping |

Operands may be fields, other expressions, named physical constants (`Rgas`,
`P0`, ...), or numeric literals. Constant names are not case sensitive. An
operand that names both a constant and a field (including a name introduced
with `:=`) is rejected. Earth's rotation rate is `omega_earth`; `omega` is the
vertical pressure velocity field.

```yaml
field_names:
  - p_scaled   := p_mid/100
  - T_scaled   := T_mid*0.5
  - dry_air    := p_mid - qv*p_mid
  - p_ratio    := p_mid / P0
```

A numeric literal has no units of its own. Added to or subtracted from a
field, it takes the field's units, so `T_mid - 273.15` is in K (and holds the
temperature in degrees Celsius). Multiplying or dividing by one keeps the units
of the field, so `p_mid/100` holds the pressure in hPa, but is written with the
units of `p_mid`, which are Pa; nothing converts units for you. A named
constant keeps its units: `T_mid - Tmelt` is in K, while `qv + Tmelt` is
rejected when the stream is set up, since `+` and `-` need operands with the
same units.

An operation on constants alone is a constant too: `T_mid*(Rair/Cpair)` works, and
so does `T_mid*kappa` with `kappa := Rair/Cpair` in `aliases:`. Literals alone stay
literals, so `T_mid+(2+3)` is in K. Other rank-0 fields, like `ps.mean('col')`, are
not scalars: use `ps - ps.mean('col').broadcast_like(ps)`.

Precedence is the usual one, so `qc+qv*p_mid` is `qc+(qv*p_mid)`, `2*qv**2` is
`2*(qv**2)`, and `-qv**2` is `-(qv**2)`. When in doubt, parenthesize. (That example only illustrates grouping: `qc+(qv*p_mid)`
adds a mixing ratio to a pressure, and is rejected at run time for incompatible
units, while `(qc+qv)*p_mid` is fine.)

## Functions

Most functions are written as methods on the field they act on, `X.f(..)`, and
are named after their [xarray](https://docs.xarray.dev) counterparts wherever
there is an honest analogue. Elementwise math is written as plain functions,
`f(X)`, as in numpy; see [Math functions](#math-functions). Each function has
one spelling only: `X.log()` and `mean(X, 'lev')` are rejected, with a message
saying how to write them.

| Expression | Meaning |
| ---------- | ------- |
| `X.isel(lev=10)` | `X` at level 10 |
| `X.isel(lev=0)` | `X` at the model top |
| `X.isel(lev=-1)` | `X` at the lowest level |
| `X.interp(p_mid=500, units='hPa')` | midpoint field `X` interpolated to 500 hPa |
| `Xi.interp(p_int=500, units='hPa')` | interface field `Xi` interpolated to 500 hPa |
| `X.interp(height_mid=10)` | `X` interpolated to 10 m above the surface |
| `X.interp(z_mid=1000)` | `X` interpolated to 1000 m above sea level |
| `X.mean('col')` | horizontal (area-weighted) mean |
| `X.mean('lev')` | vertical mean |
| `X.sum('lev')` | vertical sum |
| `X.mean('lev', weights='dp')` | vertical mean weighted by `dp` |
| `X.sum('lev', weights=W)` | vertical sum weighted by the field `W` |
| `X.where(qv>0.01)` | `X` where `qv>0.01`, missing elsewhere |
| `X.derivative('p_mid')` | vertical derivative with respect to `p_mid` |
| `X.histogram(bins=[0,1,2])` | counts of `X` in the bins `[0,1)` and `[1,2]` |
| `X.zonal_mean(bins=20)` | zonal mean in 20 latitude bins |
| `X.shift(time=1)` | `X` at the previous step |
| `X.over_dt()` | `X` divided by the timestep |
| `X.tend()` | tendency of `X` over the last step |
| `X.broadcast_like(Y)` | `X` broadcast to the layout of `Y` |
| `p_mid.searchsorted(500, units='hPa')` | index of the first level with pressure above 500 hPa |
| `z_mid.searchsorted(1000)` | index of the first level below 1000 m above sea level |
| `height_mid.searchsorted(100)` | index of the first level below 100 m above the surface |
| `cldfrac_tot.aerocom_weights('top')` | per level, the probability that it is the cloud top (`'bot'`: bottom) |
| `X.sum('lev', weights=cldfrac_tot.aerocom_weights('top'))` | `X` at cloud top |
| `X.sum('lev', weights=cldfrac_tot.aerocom_weights('top', phase='liq'))` | `X` at liquid cloud top (`'ice'`: at ice cloud top) |
| `cldfrac_tot.aerocom_weights('top').sum('lev')` | the cloud fraction seen from above |

Notes:

- `isel` indexes levels the way xarray does: `lev=0` is the model top and
  `lev=-1` the bottom. Other negative indices are rejected, since they cannot
  be resolved without knowing the level count.
- `interp` takes exactly one coordinate, named after the field that holds it: `p_mid` or
  `p_int` (the pressure), `z_mid` or `z_int` (the height above sea level), or `height_mid`
  or `height_int` (the height above the surface). These are the fields the model provides,
  which can also be written to the output. The coordinate must be on the layout of the field
  that is interpolated: `_mid` for a field on the midpoints, and `_int` for one on the
  interfaces; anything else is an error. `units` defaults to `Pa` for the pressure, and to
  `m` for the heights.
- **A target outside a column's data range is filled with the missing-value
  marker, except near the surface with `height_mid`/`height_int`.** `interp(p_mid=..)`
  fills at either end: there is no meaningful way to extrapolate past the model
  top or below the surface in pressure space. `interp(z_mid=..)`
  does the same at both ends, since a target elevation can legitimately sit
  below a mountain's surface, where the quantity is not defined. But
  `interp(height_mid=..)` is expected to always be well formed
  close to the ground -- `wind_speed.interp(height_mid=2)` should mean something
  even when the lowest model level sits well above 2m -- so it *extrapolates*
  using the nearest level instead of filling when the target is below the
  bottom entry. That exception is for the near-surface end only: above the
  model top, `height_mid` fills too, exactly like the other two cases.
- **`shift` looks BACK in time**, following xarray's sign convention: a positive
  shift moves data forward, so `shift(time=1)` is the value from the *previous*
  step. `shift(time=-1)` would be the value from a step *ahead*, which a running
  model cannot know, and is rejected -- do not read it as "one step back" by
  analogy with `isel(lev=-1)`. Only `time=1` is available, since only one step
  of history is kept.
- **A shift of a shift is rejected.** `X.shift(time=1).shift(time=1)` would be
  one step back, not two: a shift copies its operand at the start of each step,
  and an operand that is itself a shift has already been updated by then. So it
  is rejected at setup, and so are the same through an alias
  (`l1 := X.shift(time=1)`, then `l1.shift(time=1)`) and
  `X.shift(time=1).tend()`. For two steps back, put an operation between
  the shifts: `(X.shift(time=1)*1.0).shift(time=1)` (on the first step of a
  run, see [the first step](field_prev.md#the-first-step)). The shift of any other
  expression is one step back, e.g. `bt1.shift(time=1)` with
  `bt1 := X - X.shift(time=1)`.
- **`shift(time=1)` of a diagnostic needs a stream that evaluates every step.**
  An instant stream evaluates diagnostics on output steps only, so the value
  one *model step* back does not exist there unless the stream writes every
  step (`frequency_units: nsteps` with `frequency: 1`). In any other instant
  stream, `(qv*T_mid).shift(time=1)` is rejected at setup, and so is
  `(qv*T_mid).tend()`; use an averaged stream. The shift of a model field
  (`T_mid.shift(time=1)`) is one model step in any stream.
- `mean('col')` is always area weighted, so `weights` does not apply to it.
  `weights` for `'lev'` is `'dp'`, `'dz'`, or a field or expression `W`, such
  as `cldfrac_tot`. `W` must not be masked.
- `broadcast_like` repeats `X` along the dimensions of `Y` that `X` lacks, so that
  `X` can be combined with `Y`. E.g., `dp.broadcast_like(horiz_winds)` would produce
  a version of `dp` (call it `dp_bcast`) with layout `(ncol,2,lev)`, where
  `dp_bcast(i,:,k)==dp(i,k)`. The layout of `X` must be an ordered subset of
  that of `Y`. Notice that `Y` is only used for its layout, its values are
  never read.
- `where` takes a single comparison. `and`/`or` are not supported; chain
  `where(..)` calls instead. A chain is the intersection of its conditions:
  `X.where(A>0).where(B>0)` is valid only where both hold.
- **`X.sum('lev')` of a masked `X` is masked where no level is valid.** Invalid
  levels are skipped, and a column with none left has no sum; it is written as
  missing rather than as 0. `mean('lev')` behaves the same way. This is
  xarray's `sum('lev', min_count=1)`, not its default `sum('lev')`, which
  would give 0. A sum weighted by a field, `X.sum('lev', weights=W)`, gives 0,
  as xarray's weighted sum does.
- **A scalar threshold is in the field's own units, as the model stores them.**
  `T_mid.where(T_mid<273.15)` is in kelvin, and `p_mid.where(p_mid>85000)` in
  pascals, not hectopascals. A comparison between two *fields* is checked when
  the stream is set up: `T_mid.where(T_mid>qv)` is rejected, since the units
  differ. (A field that never declared its units is not checked.)
- **`mask` and `lev` are placeholders, not fields.** Neither exists in the field
  manager, and neither means anything on its own. `mask` is only legal as the
  receiver of `.where(..)`: `mask.where(cond)` is the 0/1 indicator of `cond`
  itself, rather than some field sampled by it. `lev` is only legal as the left
  operand of the comparison inside `where(..)`, where it means the level index.
  So `mask.where(lev>5)` is a request, while `mask`, `mask*1.0`,
  `mask.mean('lev')` and `lev>5` are not: each of those leaves `mask` or `lev`
  as an operand to be resolved on its own, and the run aborts with
  `The key 'mask' is not associated to any registered product`, since it is
  neither a field nor a diagnostic. Neither name comes from xarray.
- A negative number is written as it reads, as a threshold or as a factor:
  `omega.where(omega<=-0.1)`, `-2*T_mid`, `T_mid*(-2)`. In a `where`
  condition, the field goes on the left of the comparison.
- **`over_dt` and `tend` cannot go in an `instant` stream.** An instant stream
  takes a snapshot at `t0`, before any step has run, and `dt` is zero there, so
  the diagnostic aborts with "dt must be positive". Write them to an averaged
  stream (`averaging_type: average`, `max`, `min`) instead. This is a property
  of the diagnostic, not of the syntax.
- **A `mask.where(..)` result cannot be written to file as is.** Its output
  has `int` data type and every variable is written as a real, so listing
  `mask.where(..)` in `field_names` is rejected when the stream is set up.
  Multiplying by 1 promotes it to `Real`, and `mask.where(ps>100000)*1.0`
  writes fine. Note the `*1.0` applies to the field that `where` produced,
  which is a perfectly ordinary field; it is not an operation on `mask`, which
  per the bullet above cannot be multiplied.
- `X.tend()` is shorthand for `(X - X.shift(time=1)).over_dt()`, and inherits
  the `over_dt` restriction above.
- `searchsorted` gives, per column, the index of the first level whose pressure is
  above the target pressure (for a height, which decreases with the level index,
  the first level below the target); the index is `nlevs` if there is none. That is
  numpy's `searchsorted(side='right')` along the level dimension. Its receiver picks
  the coordinate: `p_mid`/`p_int` for a pressure (`units` defaults to `Pa`),
  `z_mid`/`z_int` for a height above sea level, and `height_mid`/`height_int` for a
  height above the surface (`units` defaults to `m`). `interp(..)` is built on it, so
  fields interpolated to the same target share one search. Its output has `int` data
  type, so like `mask.where(..)` it cannot be written as is.
- `histogram` bins the way numpy's `histogram` and xhistogram do: n edges make
  n-1 bins, each bin includes its lower edge, the last bin also includes its
  upper edge, and values outside the edges are not counted. To count the tails,
  add edges beyond any value the field takes, e.g.
  `bins=[-1e30,0,1e-5,1e-4,1e30]`. Bin edges are numbers in increasing order;
  they may be negative, and may be written with an exponent
  (`bins=[-1,0,1e-5,1e-4]`). The counts are over every entry of `X` on every
  rank, as with xhistogram's default `dim=None`.
- `aerocom_weights` gives, per level, the AeroCom cloud-top (`'top'`) or
  cloud-bottom (`'bot'`) weights: the probability that the level is the first
  cloudy level seen from above (or below), under the maximum-random overlap
  assumption, times, with `phase='liq'` (`'ice'`), the share of liquid (ice) in
  its condensate. Its receiver must be `cldfrac_tot`. A field at cloud top is
  the sum weighted by them, `X.sum('lev', weights=cldfrac_tot.aerocom_weights('top'))`
  (a sum, not a mean), and their sum, `cldfrac_tot.aerocom_weights('top').sum('lev')`,
  is the cloud fraction seen from above. `X` must be finite at every level,
  including those with zero weight, since 0 times NaN is NaN. The in-cloud
  droplet number per volume at liquid cloud top is
  `(nc*pseudo_density/dz/gravit/cldfrac_tot.where(cldfrac_tot>0)).sum('lev', weights=cldfrac_tot.aerocom_weights('top', phase='liq'))`,
  where the `where(..)` masks the levels with no cloud, which the sum skips.
  Fields sampled at the same position and phase share one computation of the
  weights. See [the AeroCom algorithm](../../technical/aerocom_cldtop.md).
  In an output yaml, the `aliases:` section saves typing the weights in full
  for every field:

  ```yaml
  aliases:
    - liqtop := cldfrac_tot.aerocom_weights('top', phase='liq')
    - icetop := cldfrac_tot.aerocom_weights('top', phase='ice')
  field_names:
    - rel_liqtop := eff_radius_qc.sum('lev', weights=liqtop)
    - rei_icetop := eff_radius_qi.sum('lev', weights=icetop)
  ```

### Math functions

| Expression | Meaning | Output units |
| ---------- | ------- | ------------ |
| `log(X)` | natural logarithm | none |
| `exp(X)` | exponential | none |
| `sqrt(X)` | square root | `sqrt(u)` |
| `abs(X)` | absolute value | `u` |
| `pow(X, p)`, `X**p` | `X` to the power `p` (a constant `X` can be raised to a field `p`) | `u^p` |

```yaml
field_names:
  - log_qv   := log(qv, invalid='mask')
  - log_T    := log(T_mid, units='ignore')
  - exner    := pow(p_mid/P0, 0.2857)
  - exner_c  := pow(p_mid/P0, Rair/Cpair)
  - cbrt_qv  := qv**(1/3)
  - qt_sq    := (qc+qv)**2
  - ze_lin   := 10**(diag_equiv_reflectivity/10)
```

Two keywords control what happens where the math does not:

- **`invalid='nan'` or `'mask'`** (`log`, `sqrt`, `pow`): what an entry outside
  the function's domain becomes. That is `X<=0` for `log`, `X<0` for `sqrt`, and
  for `pow`, `X<0` unless `p` is an integer, and `X==0` unless `p>0`.
  - `'nan'`, the default, computes it anyway, giving NaN (or `-inf` for
    `log(0)`). Use it when you do not expect any: with floating point exceptions
    enabled, the run stops right there, which is the point.
  - `'mask'` leaves it out: the entry is missing (the fill value) in the output,
    as `where(..)` would make it.
- **`units='check'` or `'ignore'`** (`log`, `exp`): with `'check'`, the
  default, `X` must be dimensionless and unscaled (`kg/kg` is fine, `g/kg` and
  `K` are not). `'ignore'` skips the check, and the output is unitless:
  `log(T_mid, units='ignore')` is the log of the number in kelvin. `pow` has
  no `units`: its output always has the units `u^p`.

Notes:

- The exponent of `pow` is an integer (`2`, `-1`), a fraction of two integers
  (`1/3`, `-2/3`), a decimal (`0.5`, `1e-3`), or a constant: a physical constant,
  or an expression of them and numbers (`Rair/Cpair`, `Cpair/(Cpair-Rair)`).
  It is not a field. The output has units `u^p`, and a unit can only be raised
  to an integer or a fraction. So if `X` is not dimensionless and unscaled,
  write a decimal as a fraction: `pm**(1/2)`, not `pm**0.5`. We do not guess one
  for you. A constant is a decimal, so it needs the same: it works on a
  dimensionless `X` (`kg/kg`, or `p_mid/P0`), where any exponent does:
  `pow(p_mid/P0, 0.2857)`, or `pow(p_mid/P0, Rair/Cpair)`. A constant must be
  dimensionless and unscaled, as `Rair/Cpair` is.
- **`X**1/3` is `(X**1)/3`**, as `**` binds tighter than `/`. For a cube root,
  write `X**(1/3)`.
- The exponent cannot be 0, since `0^0` is not defined.
- `pow(X, 2)` and `X**2` are the same diagnostic, but two expressions:
  requesting both computes it twice.
- Entries that are already missing in `X` stay missing, and are not computed.

Named quantities are not operations, and stay plain names in an expression:
`LiqWaterPath`, `RelativeHumidity`, `z_mid`, `dz`, `precip_liq_surf_mass_flux`,
and so on.

### Where this departs from xarray

`isel`, `interp`, `mean`, `sum`, `where` and `shift` mean what they mean in
xarray, on the same arguments. The rest have no xarray spelling we could adopt:

| | |
| --- | --- |
| `histogram` | not in xarray; it is [xhistogram](https://xhistogram.readthedocs.io)'s `histogram(X, bins=..)`, with the same binning, and always reduces over every dimension |
| `derivative` | deliberately not xarray's `differentiate` (numpy's `gradient`): it is a finite-volume layer mean, built on the model's own layer thicknesses (see [Vertical derivative](vert_derivative.md)), so that, weighted by the layer thickness (`dp` or `dz`), the levels sum to the difference between the bottom and top values |
| `zonal_mean` | xarray would be `groupby_bins('lat', 20).mean()`, a call chain we cannot represent |
| `over_dt`, `tend` | no xarray equivalent |
| `mean('lev', weights=..)` | xarray would be `weighted(W).mean('lev')`, again a chain |
| `searchsorted` | named after numpy's (`side='right'`), but takes `units`, and for heights, which decrease with the level index, it looks for the first level below the target |
| `aerocom_weights` | not in xarray; named after the AeroCom recommendation it follows |

`X.mean('lev', weights=W)` is `(X*W).sum('lev')/W.sum('lev')` over the valid
entries of `X`, computed as one diagnostic rather than as a graph of three.

Two operand names have no xarray analogue at all, because they are not fields:
`mask` and `lev`, both legal only inside `where(..)`. See the note above for what they mean and where they may
appear.

## Errors

An expression that does not parse, calls a function that does not exist, or
uses an operator no diagnostic implements is rejected with a message pointing
at the offending part. Unknown function names come back with the list of
available ones.

```text
Error! Unsupported expression: no diagnostic implements the unary operator '!'.
 - subexpression: (!T_mid)
```

## Worked example

```yaml
fields:
  physics_pg2:
    aliases:
      # An intermediate: used below, but not written to file. No name needed
      # for the expression itself beyond the alias.
      - warm_T := T_mid.where(T_mid>273.15)

    field_names:
      # Column-mean temperature, but only where it is above freezing
      - warm_T_colavg := warm_T.mean('lev')
      # Surface temperature where the air is moist
      - sfc_moist_T   := T_mid.where(qv>0.0).isel(lev=-1)
      # Moisture flux
      - q_flux        := (qc+qv)*p_mid
```

## Adding a function

The set of callable functions is registered by EAMxx, in
`components/eamxx/src/share/io/eamxx_dexpr_diags.cpp`, not by `dexpr` itself.
Adding one means adding a `FunctionSpec` to the registry there and a case to the
translator that maps it onto a diagnostic; nothing under `share/dexpr` changes.

Each `FunctionSpec` carries an `example` of how the call is written. That is not
just documentation: two checks use it, so a function that does not hang together
fails fast rather than at the moment a user first writes it.

- `dexpr::validate_registry`, called where the registry is built, proves the
  example parses, matches the spec that declared it (arity, keyword names,
  required keywords, and whether it is written `X.f(..)` or `f(..)`), and really
  calls that function. Declare `mean` as taking no positional arguments while
  writing `T_mid.mean('lev')` and this catches it.
- The `dexpr_every_registered_function_is_buildable` case in
  `src/share/io/tests/create_diag.cpp` runs every example through
  `create_diagnostic`, so a function registered without a translator case is
  caught too.

So adding a function means: register it with an example, translate it, and both
checks come along for free. The `dexpr` command line tool does the same for the
generic vocabulary -- `dexpr check "<expr>"` and `dexpr check-registry`.

Those two checks stop at "a diagnostic was built". Every expression on this page
is also run end to end -- computed and written to NetCDF -- by the standalone
test in
`components/eamxx/tests/multi-process/dynamics_physics/homme_shoc_cld_p3_rrtmgp_pg2`,
which carries two extra output streams for the purpose: `output_diags_ins.yaml`
and, for the ones an instant stream cannot hold, `output_diags_avg.yaml`. Keep
them in step with this page: an example added here belongs in one of those.
