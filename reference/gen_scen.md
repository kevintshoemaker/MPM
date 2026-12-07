# Build a scenario list for MPM functions

A convenience wrapper that turns life-history parameters given as plain
numbers into the data frames that
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md),
[`do_aas()`](https://kevintshoemaker.github.io/MPM/reference/do_aas.md)
and
[`do_fas()`](https://kevintshoemaker.github.io/MPM/reference/do_fas.md)
expect. The elements of the returned list are passed to those functions
one by one, as in the examples.

## Usage

``` r
gen_scen(fysurv, jsurv, asurv, fec, dur, ramp)
```

## Arguments

- fysurv:

  Numeric scalar. First-year survival probability (birth to age 1).

- jsurv:

  Either a numeric vector of mean annual juvenile survival rates (one
  per juvenile stage) or a data frame with one row per juvenile stage
  and columns `mean` and, for a survival ramp, `min`: the survival at
  the start of the stage, or `NA` to start from the survival of the
  previous stage.

- asurv:

  Either a numeric scalar (annual adult survival probability) or a
  one-row data frame with columns `mean`, `old_age` (age when senescence
  begins) and `max_age` (maximum age). Adult survival is `mean` up to
  `old_age` and then declines linearly to 0 at `max_age`. Set `old_age`
  equal to `max_age` for constant adult survival with a hard maximum
  age. Only
  [`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)
  uses `old_age` and `max_age`.

- fec:

  Numeric scalar. Annual fecundity: female offspring per adult female
  per year, before first-year survival. For fecundity that changes with
  age, a data frame with columns `age` and `fec` (see
  [`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)).

- dur:

  Either a numeric vector of stage durations in years (one per juvenile
  stage) or a data frame with one row per juvenile stage and columns
  `dur` (mean), `min` and `max` for variable stage durations, and
  optionally `sd` for their standard deviation. See
  [`vari_dur()`](https://kevintshoemaker.github.io/MPM/reference/vari_dur.md)
  for how the distribution of durations is built. A list of duration
  distributions, as described for argument `t` of
  [`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md),
  is passed on unchanged. Age at first reproduction is `sum(dur) + 1`.

- ramp:

  Logical. Only used when `jsurv` is a vector. If `TRUE`, juvenile
  survival ramps within each stage, starting from the survival of the
  previous stage (first-year survival for the first stage) and matching
  the specified mean. If `jsurv` is a data frame this argument is
  ignored: a ramp is used when the data frame has a `min` column.

## Value

A named list with elements `fysurv` (numeric), `jsurv` (data frame),
`asurv` (data frame), `fec` (numeric) and `dur` (data frame),
corresponding to the arguments `fys`, `js`, `as`, `f` and `t` of
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md),
[`do_aas()`](https://kevintshoemaker.github.io/MPM/reference/do_aas.md)
and
[`do_fas()`](https://kevintshoemaker.github.io/MPM/reference/do_fas.md).

## Details

The life cycle has one or more juvenile stages followed by a single
adult stage, and only adults reproduce. The models use a pre-breeding
census, so the youngest class is age 1 and first-year survival is
applied to fecundity, not to a class of its own.

## Examples

``` r
# Single juvenile stage, fixed duration, no ramp
scen <- gen_scen(
  fysurv = 0.45,
  jsurv  = 0.75,
  asurv  = 0.96,
  fec    = 1.5,
  dur    = 9,
  ramp   = FALSE
)

mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)

# Two juvenile stages with survival ramp
scen2 <- gen_scen(
  fysurv = 0.45,
  jsurv  = data.frame(mean = c(0.5, 0.8), min = c(0.25, 0.65)),
  asurv  = 0.95,
  fec    = 2.29,
  dur    = c(3, 4),
  ramp   = TRUE
)

# Variable age at maturity and a maximum age of 60
scen3 <- gen_scen(
  fysurv = 0.45,
  jsurv  = 0.75,
  asurv  = data.frame(mean = 0.96, old_age = 60, max_age = 60),
  fec    = 1.5,
  dur    = data.frame(dur = 9, min = 6, max = 13),
  ramp   = FALSE
)
```
