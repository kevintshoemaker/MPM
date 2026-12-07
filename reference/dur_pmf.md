# Stage duration distribution as plain vectors

Internal. The computation behind
[`vari_dur()`](https://kevintshoemaker.github.io/MPM/reference/vari_dur.md),
returning a list instead of a data frame.

## Usage

``` r
dur_pmf(meand, mind, maxd, sdd = NULL)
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

A list with `dur` (possible durations) and `prob` (their probabilities).
