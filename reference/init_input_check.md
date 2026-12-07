# Validate inputs for MPM functions

Checks that all arguments passed to the main MPM functions are of the
correct type and structure before any computation begins: survival rates
between 0 and 1, non-negative fecundity, positive stage durations with
the mean inside the minimum and maximum, one row per juvenile stage in
`js` and `t`, and, for senescence, whole-number `old_age <= max_age`
with `max_age` beyond the last juvenile age.

## Usage

``` r
init_input_check(fys, js, as, f, t)
```

## Arguments

- fys:

  Numeric scalar. First-year survival (birth to age 1). In a
  pre-breeding census model this is folded into the fertility term.

- js:

  Data frame of annual juvenile survival rates, one row per juvenile
  stage. Either one column (`mean`) for constant survival, or two
  columns (`mean`, `min`) when a survival ramp is requested, where `min`
  is the survival at the start of the stage and `NA` means start from
  the survival of the previous stage.

- as:

  Data frame of adult survival, with one row. Either one column (`mean`)
  or three columns (`mean`, `old_age`, `max_age`); the last two specify
  senescence and a maximum age.

- f:

  Numeric scalar. Annual fecundity: female offspring produced per adult
  female per year. Does **not** include first-year survival (that is
  handled via `fys`); the fertility entries of the matrix are `f * fys`.
  For fecundity that changes with age,
  [`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)
  also accepts a data frame with columns `age` and `fec`: the fecundity
  of adults at those ages, interpolated linearly in between and constant
  beyond the first and last age listed.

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

Invisibly returns `NULL`. Called for its side-effect of stopping with an
informative error message if any input is invalid.

## Details

[`gen_scen()`](https://kevintshoemaker.github.io/MPM/reference/gen_scen.md)
builds `js`, `as` and `t` in the required form from plain numbers.
