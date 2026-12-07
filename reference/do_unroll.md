# Construct an age-based MPM by unrolling stage durations

Converts life-history parameters into a full age-based (Leslie-type)
matrix by "unrolling" each juvenile stage into its constituent annual
age classes. Supports fixed or variable stage durations, optional
within-stage survival ramps, and adult senescence with a maximum age.
This is generally the recommended method for modeling any age-structured
population.

## Usage

``` r
do_unroll(fys, js, as, f, t)
```

## Arguments

- fys:

  Numeric scalar. First-year survival (birth to age 1). In a
  pre-breeding census model this is folded into the fertility term.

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
  For fecundity that changes with age, `do_unroll()` also accepts a data
  frame with columns `age` and `fec`: the fecundity of adults at those
  ages, interpolated linearly in between and constant beyond the first
  and last age listed.

- t:

  Stage durations in years. Usually a data frame with one row per
  juvenile stage: either one column (`dur`) for fixed duration, or three
  columns (`dur`, `min`, `max`) for variable durations, where `dur` is
  the mean, with an optional fourth column (`sd`) for the standard
  deviation (`NA` for the default; see
  [`vari_dur()`](https://kevintshoemaker.github.io/MPM/reference/vari_dur.md)).
  A fixed non-integer duration is treated by `do_unroll()` as a mix of
  the two neighbouring integer durations. To give the distribution of
  durations directly, `t` can instead be a list with one element per
  juvenile stage, each either a single number (fixed duration) or a data
  frame with columns `dur` (whole numbers of years) and `prob` (their
  probabilities, summing to 1), such as the output of
  [`vari_dur()`](https://kevintshoemaker.github.io/MPM/reference/vari_dur.md).
  With one juvenile stage the data frame can be passed without wrapping
  it in a list.

## Value

A square numeric age-based matrix of dimension
`(total ages) x (total ages)`. The dominant eigenvalue equals lambda;
[`lambda_mpm()`](https://kevintshoemaker.github.io/MPM/reference/lambda_mpm.md)
and
[`r0_mpm()`](https://kevintshoemaker.github.io/MPM/reference/r0_mpm.md)
return lambda and lifetime replacement (R0) from this matrix without an
eigen-decomposition.

## Details

**Pre-breeding census model.** The census occurs just before the
breeding event, so the youngest class is age 1 and the fertility entries
of the first row are `f * fys` (fecundity times first-year survival) for
adults. Survival from each age to the next is on the subdiagonal.

**Matrix dimension.** Without senescence the matrix has
`sum(stage durations) + 1` classes: one per juvenile age, plus a single
adult class with a self-loop equal to adult survival. When `as`
specifies senescence the matrix has `max_age` classes, adults are
followed by age, and the last class has no survival.

**Stage durations.** Each juvenile stage has a probability distribution
of durations, and these are convolved across stages to give the fraction
of each age class in each stage. A fixed integer duration is a single
value. A fixed non-integer duration is split between the two
neighbouring integers so that the mean is matched. When `t` has columns
`dur`, `min` and `max`, the distribution is the maximum-entropy
distribution returned by
[`vari_dur()`](https://kevintshoemaker.github.io/MPM/reference/vari_dur.md),
with the standard deviation taken from a fourth column `sd` if there is
one. A distribution can also be given directly, as a data frame with
columns `dur` and `prob`; see the examples. With variable durations the
matrix dimension is `sum(maximum durations) + 1`.

**Survival ramp.** When `js` has a `min` column, annual survival within
each stage follows a monotonically increasing or decreasing curve
(computed by
[`ramp_fun()`](https://kevintshoemaker.github.io/MPM/reference/ramp_fun.md))
that matches the specified mean. It starts at the specified minimum, or,
if `min = NA`, from the mean survival of the previous stage (first-year
survival for the first stage), and heads toward the mean survival of the
next stage. The ramp of a stage covers the ages from the end of the
previous stage for the mean duration of the stage, and the mean is
matched over the whole ages in that span. Individuals that enter the
stage earlier or leave it later than that, which happens with variable
durations, keep the survival at the nearer end of the ramp.

**Fecundity by age.** When `f` is a data frame with columns `age` and
`fec`, an adult of a listed age has the listed fecundity. Between listed
ages fecundity is interpolated linearly, and outside them it stays at
the first or last value, so two rows describe a linear rise from one
level to another. Individuals that are still juvenile at a given age do
not reproduce, whatever the table says. Without a maximum age the matrix
is extended to the last listed age, and the final class holds all older
adults.

**Senescence.** When `as` has columns `old_age` and `max_age`, adults
are unrolled by age, survival declines linearly from `mean` at `old_age`
to 0 at `max_age`, and no individual survives beyond `max_age`. Setting
`old_age` equal to `max_age` gives constant adult survival with a hard
maximum age.

## References

Kendall, B.E., Fujiwara, M., Diaz-Lopez, J., Schneider, S., Voigt, J.
and Wiesner, S., 2019. Persistent problems in the construction of matrix
population models. *Ecological modelling*, 406, pp.33-43.

## See also

[`lambda_mpm()`](https://kevintshoemaker.github.io/MPM/reference/lambda_mpm.md),
[`r0_mpm()`](https://kevintshoemaker.github.io/MPM/reference/r0_mpm.md),
[`do_aas()`](https://kevintshoemaker.github.io/MPM/reference/do_aas.md),
[`do_fas()`](https://kevintshoemaker.github.io/MPM/reference/do_fas.md),
[`ramp_fun()`](https://kevintshoemaker.github.io/MPM/reference/ramp_fun.md),
[`vari_dur()`](https://kevintshoemaker.github.io/MPM/reference/vari_dur.md)

## Examples

``` r
# Fixed duration, no ramp
scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
                 fec=1.5, dur=9, ramp=FALSE)
mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
lambda_mpm(mat)
#> [1] 1.00742
r0_mpm(mat)
#> [1] 1.267054

# Variable stage duration with survival ramp
scen7 <- gen_scen(
  fysurv = 0.45,
  jsurv  = data.frame(mean = 0.75, min = 0.5),
  asurv  = 0.95,
  fec    = 2.29,
  dur    = data.frame(dur=9, min=6, max=13),
  ramp   = TRUE
)
mat7 <- do_unroll(scen7$fysurv, scen7$jsurv, scen7$asurv,
                  scen7$fec, scen7$dur)
lambda_mpm(mat7)
#> [1] 1.010556

# The same, with a wider spread of durations (standard deviation 2.5)
dur_sd <- data.frame(dur=9, min=6, max=13, sd=2.5)
lambda_mpm(do_unroll(scen7$fysurv, scen7$jsurv, scen7$asurv, scen7$fec, dur_sd))
#> Warning: stage duration: a standard deviation of 2.5 is not attainable with mean 9 on 6-13; mean kept, standard deviation set to 2.26 (this warning is shown once per session)
#> [1] 1.011615

# Fecundity rising with age: 1 at age 10, 3 from age 25 onward
fec_tab <- data.frame(age=c(10, 25), fec=c(1, 3))
mat_f <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, fec_tab, scen$dur)
dim(mat_f)
#> [1] 25 25
lambda_mpm(mat_f)
#> [1] 1.022391

# A duration distribution given directly: one table per juvenile stage
dur_tab <- list(data.frame(dur=7:10, prob=c(0.1, 0.4, 0.3, 0.2)))
lambda_mpm(do_unroll(scen7$fysurv, scen7$jsurv, scen7$asurv, scen7$fec, dur_tab))
#> [1] 1.01133
```
