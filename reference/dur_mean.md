# Mean duration of each juvenile stage

Internal. Reads the mean stage durations from any of the accepted forms
of the `t` argument, and reports whether any stage has a variable
duration.

## Usage

``` r
dur_mean(t)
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

## Value

A list with `mean` (numeric vector, one per stage) and `var` (logical).
