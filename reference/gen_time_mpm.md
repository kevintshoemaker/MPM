# Generation time of an unrolled matrix

Computes the generation time for a matrix built by
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)
from its survivorship and fertility schedule, without an
eigen-decomposition.

## Usage

``` r
gen_time_mpm(mat, type = c("stable", "cohort"))
```

## Arguments

- mat:

  Square numeric matrix from
  [`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md):
  fertility in the first row, survival on the subdiagonal and,
  optionally, a self-loop in the last class. Matrices from
  [`do_aas()`](https://kevintshoemaker.github.io/MPM/reference/do_aas.md)
  and
  [`do_fas()`](https://kevintshoemaker.github.io/MPM/reference/do_fas.md)
  are not accepted.

- type:

  Character. `"stable"` (the default) or `"cohort"`.

## Value

Numeric scalar. Generation time in years (`NA` if there is no
reproduction).

## Details

With `l_x` the survival from age 1 to age `x` and `m_x` the fertility of
age `x`:

- `type = "stable"`: the mean age of the mothers of the offspring
  produced in a population at its stable age distribution,
  `sum_x x l_x m_x lambda^(-x)`.

- `type = "cohort"`: the mean age at which a female produces her
  offspring, `sum_x x l_x m_x / R0`.

The two are equal when lambda is 1. In a declining population the stable
value is the larger, because old mothers are relatively more common. A
self-loop in the last class (adults with no maximum age) is summed as an
infinite geometric tail. In a declining population with no maximum age,
lambda is only just above adult survival and the stable value can be
very large (hundreds of years); the cohort value, or a maximum age, is
then more informative.

The matrices follow a pre-breeding census, so "offspring" are counted at
age 1 and a mother of age `x` is exactly `x` years older than the
one-year-olds she contributes.

## See also

[`lambda_mpm()`](https://kevintshoemaker.github.io/MPM/reference/lambda_mpm.md),
[`r0_mpm()`](https://kevintshoemaker.github.io/MPM/reference/r0_mpm.md),
[`stable_age_mpm()`](https://kevintshoemaker.github.io/MPM/reference/stable_age_mpm.md)

## Examples

``` r
scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
                 fec=1.5, dur=9, ramp=FALSE)
mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
gen_time_mpm(mat)
#> [1] 30.24467
gen_time_mpm(mat, type="cohort")
#> [1] 34
log(r0_mpm(mat)) / log(lambda_mpm(mat))   # a third definition, in between
#> [1] 32.01824
```
