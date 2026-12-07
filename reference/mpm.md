# Build a matrix population model in one call

Takes life-history parameters as plain numbers (or data frames, for the
optional features), builds the matrix, and returns it with its inputs
attached, so that printing it shows the population growth rate, lifetime
replacement and generation time. It combines
[`gen_scen()`](https://kevintshoemaker.github.io/MPM/reference/gen_scen.md)
with
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md),
[`do_aas()`](https://kevintshoemaker.github.io/MPM/reference/do_aas.md)
or
[`do_fas()`](https://kevintshoemaker.github.io/MPM/reference/do_fas.md).

## Usage

``` r
mpm(
  fysurv,
  jsurv,
  asurv,
  fec,
  dur,
  ramp = FALSE,
  method = c("unroll", "aas", "fas")
)

# S3 method for class 'mpm'
summary(object, ...)

# S3 method for class 'mpm'
print(x, ...)
```

## Arguments

- fysurv:

  Numeric scalar. First-year survival probability (birth to age 1).
  Alternatively a list made by
  [`gen_scen()`](https://kevintshoemaker.github.io/MPM/reference/gen_scen.md),
  in which case the next five arguments are not needed.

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

  Logical. Only used when `jsurv` is a vector: whether juvenile survival
  ramps within each stage. Default `FALSE`.

- method:

  Character. `"unroll"` (the default and recommended method), `"aas"` or
  `"fas"`.

- object, x:

  An object returned by `mpm()`.

- ...:

  Not used.

## Value

A square numeric matrix of class `"mpm"`, with attributes `scen` (the
inputs, as returned by
[`gen_scen()`](https://kevintshoemaker.github.io/MPM/reference/gen_scen.md))
and `method`.

## Details

The result is an ordinary numeric matrix with class `"mpm"` added, and
can be passed to
[`lambda_mpm()`](https://kevintshoemaker.github.io/MPM/reference/lambda_mpm.md),
[`r0_mpm()`](https://kevintshoemaker.github.io/MPM/reference/r0_mpm.md),
[`gen_time_mpm()`](https://kevintshoemaker.github.io/MPM/reference/gen_time_mpm.md),
[`stable_age_mpm()`](https://kevintshoemaker.github.io/MPM/reference/stable_age_mpm.md),
[`repro_value_mpm()`](https://kevintshoemaker.github.io/MPM/reference/repro_value_mpm.md),
[`life_expect_mpm()`](https://kevintshoemaker.github.io/MPM/reference/life_expect_mpm.md)
and
[`sens_mpm()`](https://kevintshoemaker.github.io/MPM/reference/sens_mpm.md),
or to any function that takes a matrix.
[`summary()`](https://rdrr.io/r/base/summary.html) returns the headline
numbers as a named vector. Printing shows the summary rather than the
entries; use `unclass(x)` or `x[, ]` for the plain matrix.

## Methods (by generic)

- `summary(mpm)`: Lambda, R0, generation time (stable and cohort) and
  life expectancy at age 1, as a named numeric vector. Only lambda is
  available for the stage-based methods.

- `print(mpm)`: Prints the size of the matrix and the summary.

## See also

[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md),
[`gen_scen()`](https://kevintshoemaker.github.io/MPM/reference/gen_scen.md),
[`sens_mpm()`](https://kevintshoemaker.github.io/MPM/reference/sens_mpm.md)

## Examples

``` r
m <- mpm(fysurv=0.45, jsurv=0.75, asurv=0.96, fec=1.5, dur=9)
m
#> Matrix population model, pre-breeding census
#>   method: unroll, 10 age classes
#>   lambda                            1.0074
#>   lifetime replacement (R0)         1.2671
#>   generation time, stable (years)   30.245
#>   generation time, cohort (years)   34
#>   life expectancy at age 1 (years)  5.0768
summary(m)
#>          lambda              R0        gen_time gen_time_cohort     life_expect 
#>        1.007420        1.267054       30.244672       34.000000        5.076778 
sens_mpm(m)
#>   parameter value  sensitivity  elasticity
#> 1       fys  0.45  0.074020007  0.03306367
#> 2       js1  0.75  0.399708036  0.29757307
#> 3        as  0.96  0.702426930  0.66936326
#> 4         f  1.50  0.022206002  0.03306367
#> 5        t1  9.00 -0.009920355 -0.08862560

# Survival ramp, variable age at maturity and a maximum age of 60
mpm(fysurv = 0.45,
    jsurv  = data.frame(mean = 0.75, min = 0.5),
    asurv  = data.frame(mean = 0.96, old_age = 60, max_age = 60),
    fec    = 1.5,
    dur    = data.frame(dur = 9, min = 6, max = 13))
#> Matrix population model, pre-breeding census
#>   method: unroll, 60 age classes
#>   lambda                            0.99801
#>   lifetime replacement (R0)         0.94798
#>   generation time, stable (years)   26.975
#>   generation time, cohort (years)   26.616
#>   life expectancy at age 1 (years)  3.3586
```
