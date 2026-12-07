# Duration distribution of each juvenile stage

Internal. Converts the `t` argument of the MPM functions into one
duration distribution per juvenile stage. A fixed integer duration is a
point mass; a fixed non-integer duration is split between the two
neighbouring integers; a variable duration given as mean, minimum and
maximum uses
[`vari_dur()`](https://kevintshoemaker.github.io/MPM/reference/vari_dur.md);
a `dur`/`prob` table is used as it is.

## Usage

``` r
dur_dist(t)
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

A list with `mean` (mean duration of each stage) and `pmf` (a list with
one element per stage, each a list with `dur` and `prob`).
