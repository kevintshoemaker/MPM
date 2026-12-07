# Stable age distribution of an unrolled matrix

Computes the stable age distribution for a matrix built by
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md):
the proportion of the population in each class once it grows at lambda,
`w_x proportional to l_x lambda^(-x)`. This is the right eigenvector of
the matrix, obtained without an eigen-decomposition.

## Usage

``` r
stable_age_mpm(mat)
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

## Value

Numeric vector with one proportion per class, summing to 1.

## Details

The classes are those of the matrix: ages 1, 2, ... at the pre-breeding
census. Without a maximum age the last class holds all adults, and its
proportion is the sum over all adult ages.

## See also

[`repro_value_mpm()`](https://kevintshoemaker.github.io/MPM/reference/repro_value_mpm.md),
[`lambda_mpm()`](https://kevintshoemaker.github.io/MPM/reference/lambda_mpm.md)

## Examples

``` r
scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
                 fec=1.5, dur=9, ramp=FALSE)
mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
w <- stable_age_mpm(mat)
w[length(w)]   # proportion of adults
#> [1] 0.2908699
```
