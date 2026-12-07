# Shift every stage duration but one by zero, and one by `by` years

Internal helper for
[`sens_mpm()`](https://kevintshoemaker.github.io/MPM/reference/sens_mpm.md).
Works on any accepted form of `t`: the mean, minimum and maximum (or the
whole distribution) of stage `s` move together. Returns `NULL` if a
duration would fall below one year.

## Usage

``` r
shift_dur(t, s, by)
```

## Arguments

- t:

  Stage durations in years. Usually a data frame with one row per
  juvenile stage: either one column (`dur`) for fixed duration, or three
  columns (`dur`, `min`, `max`) for variable durations, where `dur` is
  the mean, with an optional fourth column (`sd`) for the standard
  deviation (`NA` for the default; see
  [`vari_dur()`](https://kevintshoemaker.github.io/MPM/reference/vari_dur.md)).
  A fixed non-integer duration is treated by
  [`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)
  as a mix of the two neighbouring integer durations. To give the
  distribution of durations directly, `t` can instead be a list with one
  element per juvenile stage, each either a single number (fixed
  duration) or a data frame with columns `dur` (whole numbers of years)
  and `prob` (their probabilities, summing to 1), such as the output of
  [`vari_dur()`](https://kevintshoemaker.github.io/MPM/reference/vari_dur.md).
  With one juvenile stage the data frame can be passed without wrapping
  it in a list.

- s:

  Integer. Juvenile stage to shift.

- by:

  Numeric. Years to add.

## Value

`t` with stage `s` shifted, or `NULL`.
