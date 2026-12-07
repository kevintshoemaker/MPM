# Life expectancy from an unrolled matrix

Computes the expected number of further years lived by an individual of
age 1 for a matrix built by
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md),
`sum_x l_x - 1/2`, where `l_x` is survival from age 1 to age `x` and
deaths are taken to fall, on average, half-way between censuses. Adding
1 gives the expected age at death of an individual that reaches age 1.

## Usage

``` r
life_expect_mpm(mat)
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

Numeric scalar. Life expectancy at age 1, in years (`Inf` if the last
class has a self-loop of 1).

## See also

[`gen_time_mpm()`](https://kevintshoemaker.github.io/MPM/reference/gen_time_mpm.md)

## Examples

``` r
scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
                 fec=1.5, dur=9, ramp=FALSE)
mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
life_expect_mpm(mat)
#> [1] 5.076778
```
