# Compute maximum-entropy distribution for variable stage duration

For a stage with a mean, minimum, and maximum duration, returns the
probability distribution over integer durations that maximizes entropy
subject to matching the mean and a standard deviation. That distribution
is `p_x proportional to exp(a x + b x^2)`, a discretised truncated
normal, and `a` and `b` are found exactly by Newton's method.

## Usage

``` r
vari_dur(meand, mind, maxd, sdd = NULL)
```

## Arguments

- meand:

  Numeric. Mean stage duration (years).

- mind:

  Numeric. Minimum stage duration (years).

- maxd:

  Numeric. Maximum stage duration (years).

- sdd:

  Numeric. Standard deviation of stage duration (years). Defaults to one
  fifth of the range, `(ceiling(maxd) - floor(mind)) / 5`.

## Value

A data frame with columns:

- `dur`:

  Integer stage durations considered.

- `prob`:

  Probability of each duration.

## Details

The standard deviation defaults to one fifth of the range of durations.
Not every combination of mean and standard deviation is attainable by a
unimodal distribution on the given range: for example, a mean equal to
the minimum is only possible if the duration is always the minimum. In
such cases the mean is kept, the closest attainable standard deviation
is used, and a warning is issued. Each such warning is shown once per
session; set `options(MPM.warn_once = FALSE)` to see it on every call.

With only two possible durations the distribution is fixed by the mean,
and `sdd` is ignored.

The result can be passed to
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)
as the duration of a stage, for example
`t = list(vari_dur(9, 5, 12, sdd = 2))`, and so can any other data frame
with columns `dur` and `prob`.

## Examples

``` r
d <- vari_dur(meand=9, mind=5, maxd=12)
plot(d$dur, d$prob, type="h", xlab="Stage duration", ylab="Probability")


# a wider distribution on the same range
d2 <- vari_dur(meand=9, mind=5, maxd=12, sdd=2)
```
