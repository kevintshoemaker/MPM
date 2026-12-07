# Maximum-entropy distribution with a given mean and variance

Internal helper. On the integer support `x`, the maximum-entropy
distribution with mean `m` and variance `v` is
`p_x proportional to exp(a x + b x^2)`, a discretised truncated normal,
which is unimodal (log-concave) when `b <= 0`. If `v` cannot be matched
by a unimodal distribution with mean `m`, the mean is kept and the
nearest attainable spread is used, with a warning.

## Usage

``` r
maxent_dur(x, m, v)
```

## Arguments

- x:

  Integer vector. Consecutive possible durations (at least three).

- m:

  Numeric scalar. Mean duration.

- v:

  Numeric scalar. Variance of duration.

## Value

Numeric vector of probabilities, one per element of `x`.
