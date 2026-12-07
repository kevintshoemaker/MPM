# Construct a stage-based MPM using the "Flat Age-Within-Stage" (FAS) method (not recommended)

Implements the "Flat Age-Within-Stage" (FAS) approximation, in which
exactly `1/t` of the survivors of each juvenile stage are assumed to
move to the next stage each year, where `t` is the stage duration. This
treats every age within a stage as equally common, which is true only
when juvenile survival equals lambda. The method is included for
comparison purposes only, and the function warns on every call.

## Usage

``` r
do_fas(fys, js, as, f, t)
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

A square numeric matrix with one class per juvenile stage and one adult
class, laid out as for
[`do_aas()`](https://kevintshoemaker.github.io/MPM/reference/do_aas.md).

## Details

Only the mean survival and mean durations are used; a warning is issued
if a survival ramp, variable durations, or `old_age` and `max_age` are
supplied.

## Warning

When juvenile survival is below lambda, as in most growing or stable
populations of long-lived species, this method overestimates the
population growth rate, often substantially. It **should not be used**
for management or conservation applications. It is retained here for
benchmarking against legacy analyses (e.g., the Gopher Tortoise SSA
model).

## References

Kendall, B.E., Fujiwara, M., Diaz-Lopez, J., Schneider, S., Voigt, J.
and Wiesner, S., 2019. Persistent problems in the construction of matrix
population models. *Ecological modelling*, 406, pp.33-43.

## See also

[`do_aas()`](https://kevintshoemaker.github.io/MPM/reference/do_aas.md),
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)

## Examples

``` r
scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96, fec=1.5,
                 dur=9, ramp=FALSE)
mat <- do_fas(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
#> Warning: this method is incorrect in most cases and can be highly misleading in many real-world species
max(Re(eigen(mat)$values))   # lambda: 1.092, against 1.007 from do_aas()
#> [1] 1.09219
```
