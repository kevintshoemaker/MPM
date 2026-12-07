# Construct a stage-based MPM using the asymptotic age-within-stage (AAS) method

Builds a stage-structured population matrix, with one class per juvenile
stage and one adult class, using the "asymptotic age-within-stage
structure" (AAS) method of Kendall et al. (2019). The fraction of each
juvenile stage that moves on each year depends on lambda, so lambda is
found first, exactly, and the matrix is then built once.

## Usage

``` r
do_aas(fys, js, as, f, t)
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

## Value

A square numeric matrix with one class per juvenile stage and one adult
class. The column of a juvenile stage holds the probability of surviving
and staying in the stage (on the diagonal) and of surviving and moving
to the next stage (below the diagonal). The last column holds fertility
`f * fys` in the first row and adult survival on the diagonal. The
dominant eigenvalue of the matrix is lambda.

## Details

Lambda is the root of the Euler-Lotka equation
`lambda^N (lambda - a) = f fys prod(s_g^t_g)`, where `s_g` and `t_g` are
the survival and duration of juvenile stage `g`, `N = sum(t_g)` and `a`
is adult survival. For fixed stage durations and constant survival
within stages this is the same lambda that
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)
gives.

The method assumes constant survival within each stage, exact (fixed)
stage durations and no senescence. If `js` has a `min` column, `t`
describes variable durations, or `as` has `old_age` and `max_age`, only
the mean survival and mean durations are used and a warning is issued.

## References

Kendall, B.E., Fujiwara, M., Diaz-Lopez, J., Schneider, S., Voigt, J.
and Wiesner, S., 2019. Persistent problems in the construction of matrix
population models. *Ecological modelling*, 406, pp.33-43.

## See also

[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md),
[`do_fas()`](https://kevintshoemaker.github.io/MPM/reference/do_fas.md)

## Examples

``` r
scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96, fec=1.5,
                 dur=9, ramp=FALSE)
mat <- do_aas(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
mat
#>            [,1]  [,2]
#> [1,] 0.73054938 0.675
#> [2,] 0.01945062 0.960
max(Re(eigen(mat)$values))   # lambda
#> [1] 1.00742
```
