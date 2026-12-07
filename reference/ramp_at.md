# Survival ramp at given positions

Internal. The curve behind
[`ramp_fun()`](https://kevintshoemaker.github.io/MPM/reference/ramp_fun.md),
evaluated at any positions `u` between 0 (survival `sa`) and `U`
(survival `sz`):
`s(u) = sa + (sz - sa) (1 - exp(-k u)) / (1 - exp(-k U))`, with `k`
chosen so that the mean over `u` is `sm`. The positions need not be
whole numbers, which is what
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)
needs when a stage starts or ends part-way through a year.

## Usage

``` r
ramp_at(sm, sa, sz, u, U)
```

## Arguments

- sm:

  Numeric scalar. Target **mean** survival across the included points.

- sa:

  Numeric scalar. Survival at the **start** of the curve.

- sz:

  Numeric scalar. Survival at the **end** of the curve. In
  [`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)
  this is the mean survival of the next stage.

- u:

  Numeric vector. Positions at which survival is wanted.

- U:

  Numeric scalar. Position of the end of the curve.

## Value

Numeric vector of survival rates, one per element of `u`.
