# Generate a within-stage survival ramp

Computes annual survival rates that increase (or decrease) monotonically
from a starting value to an ending value while matching a specified
mean.

## Usage

``` r
ramp_fun(sm, sa, sz, y, include_first = TRUE, include_last = FALSE)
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

- y:

  Whole number of at least 2. Number of points on the curve, counting
  both end points.

- include_first:

  Logical. Whether to include the first point in the mean and in the
  result. Default `TRUE`.

- include_last:

  Logical. Whether to include the last point in the mean and in the
  result. Default `FALSE`.

## Value

Numeric vector of annual survival rates: the `y` points of the curve
without any excluded end point.

## Details

The curve has `y` points, `i = 1, ..., y`:
`s_i = sa + (sz - sa) (1 - exp(-k (i - 1))) / (1 - exp(-k (y - 1)))`, so
that `s_1 = sa` and `s_y = sz`. The curvature `k` is found by
one-dimensional optimization (over -10 to 10) so that the mean of the
included points equals `sm`; the mean is matched to about four decimal
places. `sm` must lie between `sa` and `sz`, otherwise no such curve
exists and the most strongly curved one is returned.

The end points can be left out of both the mean and the returned vector.
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)
always leaves out the last point, which stands for the survival of the
next stage, and leaves out the first point when the ramp starts from the
survival of the previous stage.

## Examples

``` r
# Nine years of survival rising from 0.5 toward 0.95, with mean 0.8
r <- ramp_fun(sm=0.8, sa=0.5, sz=0.95, y=10)
plot(r, type="l", ylab="Survival", xlab="Year within stage")

mean(r)   # 0.8
#> [1] 0.8000035
```
