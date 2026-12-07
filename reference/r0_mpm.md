# Lifetime replacement (R0) of an unrolled matrix

Computes the net reproductive rate `R0 = sum_x l_x m_x` for a matrix
built by
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md),
where `l_x` is survival from age 1 to age `x` and `m_x` is the fertility
of age `x`. A self-loop in the last class (adults with no maximum age)
is included as an infinite geometric tail. Because the matrices follow a
pre-breeding census, with first-year survival folded into fertility,
`R0` is the expected number of female offspring surviving to age 1 that
a female aged 1 produces over her remaining life. `R0 < 1` exactly when
lambda `< 1`.

## Usage

``` r
r0_mpm(mat)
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

Numeric scalar. The lifetime replacement rate R0 (`Inf` if the last
class reproduces and has a self-loop of 1).

## See also

[`lambda_mpm()`](https://kevintshoemaker.github.io/MPM/reference/lambda_mpm.md),
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)

## Examples

``` r
scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
                 fec=1.5, dur=9, ramp=FALSE)
mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
r0_mpm(mat)
#> [1] 1.267054
```
