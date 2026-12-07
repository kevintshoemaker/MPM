# Population growth rate of an unrolled matrix without an eigen-decomposition

Computes lambda for a matrix built by
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)
as the root of the Euler-Lotka equation `sum_x l_x m_x lambda^(-x) = 1`,
where `l_x` is survival from age 1 to age `x` and `m_x` is the fertility
of age `x`. A self-loop in the last class (adults with no maximum age)
is included as an infinite geometric tail. The result equals the
dominant eigenvalue of the matrix (as returned, for example, by
[`popbio::lambda()`](https://rdrr.io/pkg/popbio/man/lambda.html)), but
is much faster to compute for large matrices: about 50 times faster for
a 120 x 120 matrix.

## Usage

``` r
lambda_mpm(mat, tol = 1e-13, maxit = 100)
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

- tol:

  Numeric scalar. Convergence tolerance on the Newton step in
  `log(lambda)`.

- maxit:

  Integer. Maximum number of Newton steps.

## Value

Numeric scalar. The asymptotic population growth rate lambda.

## See also

[`r0_mpm()`](https://kevintshoemaker.github.io/MPM/reference/r0_mpm.md),
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)

## Examples

``` r
scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
                 fec=1.5, dur=9, ramp=FALSE)
mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
lambda_mpm(mat)
#> [1] 1.00742
max(Re(eigen(mat)$values))   # the same, from the eigen-decomposition
#> [1] 1.00742

# constant adult survival with a maximum age of 60
scen2 <- gen_scen(fysurv=0.45, jsurv=0.75,
                  asurv=data.frame(mean=0.96, old_age=60, max_age=60),
                  fec=1.5, dur=9, ramp=FALSE)
mat2 <- do_unroll(scen2$fysurv, scen2$jsurv, scen2$asurv, scen2$fec, scen2$dur)
lambda_mpm(mat2)
#> [1] 1.00393
```
