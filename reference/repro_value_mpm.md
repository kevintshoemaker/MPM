# Reproductive values of an unrolled matrix

Computes the reproductive value of each class for a matrix built by
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md):
the relative contribution of an individual of that age to future
population growth,
`v_x = (lambda^(x-1) / l_x) sum_(y >= x) l_y m_y lambda^(-y)`, scaled so
that age 1 has value 1. This is the left eigenvector of the matrix,
obtained without an eigen-decomposition.

## Usage

``` r
repro_value_mpm(mat)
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

Numeric vector with one value per class; the first is 1. All zero if
there is no reproduction.

## See also

[`stable_age_mpm()`](https://kevintshoemaker.github.io/MPM/reference/stable_age_mpm.md),
[`lambda_mpm()`](https://kevintshoemaker.github.io/MPM/reference/lambda_mpm.md)

## Examples

``` r
scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
                 fec=1.5, dur=9, ramp=FALSE)
mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
repro_value_mpm(mat)
#>  [1]  1.000000  1.343227  1.804257  2.423526  3.255345  4.372666  5.873480
#>  [8]  7.889415 10.597271 14.234535
```
