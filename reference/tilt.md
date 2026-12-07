# Exponential tilting to match moments

Internal helper. Finds the distribution `p proportional to exp(X theta)`
on a finite support whose expectations `E[X]` equal `target`, by damped
Newton steps on the convex dual `log sum exp(X theta) - theta . target`.
This is the maximum-entropy distribution subject to those moment
constraints.

## Usage

``` r
tilt(X, target, th, tol = 1e-12, maxit = 200)
```

## Arguments

- X:

  Numeric matrix. One row per support point, one column per constrained
  statistic.

- target:

  Numeric vector. Required expectation of each column of `X`.

- th:

  Numeric vector. Starting value of `theta`.

- tol:

  Numeric scalar. Convergence tolerance on the Newton step.

- maxit:

  Integer. Maximum number of Newton steps.

## Value

A list with `p` (the probabilities), `th` (the fitted `theta`) and
`conv` (logical, whether the iteration converged).
