# Exact lambda for the AAS model

Internal helper. Solves the Euler-Lotka equation
`lambda^N (lambda - a) = F prod(s_g^t_g)`, with `N = sum(t_g)`, by
Newton's method started at or above the root.

## Usage

``` r
lambda_aas(ss, a, F, tt, tol = 1e-13, maxit = 100)
```

## Arguments

- ss:

  Numeric vector. Survival of each juvenile stage.

- a:

  Numeric scalar. Adult survival.

- F:

  Numeric scalar. Fertility (`f * fys`).

- tt:

  Numeric vector. Duration of each juvenile stage (years).

- tol:

  Numeric scalar. Convergence tolerance on the Newton step.

- maxit:

  Integer. Maximum number of Newton steps.

## Value

Numeric scalar. The asymptotic population growth rate lambda.
