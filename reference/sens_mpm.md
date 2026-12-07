# Sensitivity and elasticity of lambda to the life-history inputs

Reports how much the population growth rate from
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)
changes when each input changes: first-year survival, the mean survival
of each juvenile stage, adult survival, fecundity, and the duration of
each juvenile stage. These are sensitivities to the quantities an
ecologist estimates, not to the entries of the matrix.

## Usage

``` r
sens_mpm(fys, js, as, f, t, h = 1e-05)
```

## Arguments

- fys:

  Numeric scalar. First-year survival (birth to age 1). Alternatively a
  model returned by
  [`mpm()`](https://kevintshoemaker.github.io/MPM/reference/mpm.md), in
  which case the next four arguments are not needed.

- js:

  Data frame of annual juvenile survival rates, one row per juvenile
  stage. Either one column (`mean`) for constant survival, or two
  columns (`mean`, `min`) when a survival ramp is requested, where `min`
  is the survival at the start of the stage and `NA` means start from
  the survival of the previous stage.

- as:

  Data frame of adult survival, with one row. Either one column (`mean`)
  or three columns (`mean`, `old_age`, `max_age`); the last two specify
  senescence and a maximum age.

- f:

  Numeric scalar. Annual fecundity: female offspring produced per adult
  female per year. Does **not** include first-year survival (that is
  handled via `fys`); the fertility entries of the matrix are `f * fys`.
  For fecundity that changes with age,
  [`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)
  also accepts a data frame with columns `age` and `fec`: the fecundity
  of adults at those ages, interpolated linearly in between and constant
  beyond the first and last age listed.

- t:

  Stage durations in years. Usually a data frame with one row per
  juvenile stage: either one column (`dur`) for fixed duration, or three
  columns (`dur`, `min`, `max`) for variable durations, where `dur` is
  the mean, with an optional fourth column (`sd`) for the standard
  deviation (`NA` for the default; see
  [`vari_dur()`](https://kevintshoemaker.github.io/MPM/reference/vari_dur.md)).
  A fixed non-integer duration is treated by
  [`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)
  as a mix of the two neighbouring integer durations. To give the
  distribution of durations directly, `t` can instead be a list with one
  element per juvenile stage, each either a single number (fixed
  duration) or a data frame with columns `dur` (whole numbers of years)
  and `prob` (their probabilities, summing to 1), such as the output of
  [`vari_dur()`](https://kevintshoemaker.github.io/MPM/reference/vari_dur.md).
  With one juvenile stage the data frame can be passed without wrapping
  it in a list.

- h:

  Numeric scalar. Relative step for the differences.

## Value

A data frame with one row per input and columns `parameter` (`fys`,
`js1`, `js2`, ..., `as`, `f`, `t1`, `t2`, ...), `value`, `sensitivity`
and `elasticity`.

## Details

For the survival rates and fecundity, the sensitivity is the derivative
of lambda with respect to the input, found by a central difference of
relative size `h` (one-sided at 0 or 1), and the elasticity is the
proportional version, `(input / lambda) * sensitivity`: the percentage
change in lambda for a one percent change in the input. Everything else
is held fixed, including the starting value of a survival ramp.

For stage durations the sensitivity is the change in lambda per extra
year in the stage, `(lambda(dur + 1) - lambda(dur - 1)) / 2`, or
`lambda(dur + 1) - lambda(dur)` when the stage cannot be a year shorter.
With variable durations the whole distribution is shifted. A longer
juvenile stage also delays maturity, so this is the effect of age at
first reproduction.

When fecundity is a table by age, the whole table is scaled, so only the
elasticity is defined.

First-year survival and fecundity always have the same elasticity,
because only their product enters the model.

## See also

[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md),
[`lambda_mpm()`](https://kevintshoemaker.github.io/MPM/reference/lambda_mpm.md)

## Examples

``` r
scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
                 fec=1.5, dur=9, ramp=FALSE)
sens_mpm(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
#>   parameter value  sensitivity  elasticity
#> 1       fys  0.45  0.074020007  0.03306367
#> 2       js1  0.75  0.399708036  0.29757307
#> 3        as  0.96  0.702426930  0.66936326
#> 4         f  1.50  0.022206002  0.03306367
#> 5        t1  9.00 -0.009920355 -0.08862560
```
