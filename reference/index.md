# Package index

## Build a model

From life-history inputs to a matrix.

- [`mpm()`](https://kevintshoemaker.github.io/MPM/reference/mpm.md)
  [`summary(`*`<mpm>`*`)`](https://kevintshoemaker.github.io/MPM/reference/mpm.md)
  [`print(`*`<mpm>`*`)`](https://kevintshoemaker.github.io/MPM/reference/mpm.md)
  : Build a matrix population model in one call
- [`gen_scen()`](https://kevintshoemaker.github.io/MPM/reference/gen_scen.md)
  : Build a scenario list for MPM functions
- [`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)
  : Construct an age-based MPM by unrolling stage durations
- [`do_aas()`](https://kevintshoemaker.github.io/MPM/reference/do_aas.md)
  : Construct a stage-based MPM using the asymptotic age-within-stage
  (AAS) method
- [`do_fas()`](https://kevintshoemaker.github.io/MPM/reference/do_fas.md)
  : Construct a stage-based MPM using the "Flat Age-Within-Stage" (FAS)
  method (not recommended)

## Results from a model

Growth rate, lifetime replacement and related results for a matrix from
[`mpm()`](https://kevintshoemaker.github.io/MPM/reference/mpm.md) or
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md),
without an eigen-decomposition.

- [`lambda_mpm()`](https://kevintshoemaker.github.io/MPM/reference/lambda_mpm.md)
  : Population growth rate of an unrolled matrix without an
  eigen-decomposition
- [`r0_mpm()`](https://kevintshoemaker.github.io/MPM/reference/r0_mpm.md)
  : Lifetime replacement (R0) of an unrolled matrix
- [`gen_time_mpm()`](https://kevintshoemaker.github.io/MPM/reference/gen_time_mpm.md)
  : Generation time of an unrolled matrix
- [`stable_age_mpm()`](https://kevintshoemaker.github.io/MPM/reference/stable_age_mpm.md)
  : Stable age distribution of an unrolled matrix
- [`repro_value_mpm()`](https://kevintshoemaker.github.io/MPM/reference/repro_value_mpm.md)
  : Reproductive values of an unrolled matrix
- [`life_expect_mpm()`](https://kevintshoemaker.github.io/MPM/reference/life_expect_mpm.md)
  : Life expectancy from an unrolled matrix
- [`sens_mpm()`](https://kevintshoemaker.github.io/MPM/reference/sens_mpm.md)
  : Sensitivity and elasticity of lambda to the life-history inputs

## Building blocks

- [`vari_dur()`](https://kevintshoemaker.github.io/MPM/reference/vari_dur.md)
  : Compute maximum-entropy distribution for variable stage duration
- [`ramp_fun()`](https://kevintshoemaker.github.io/MPM/reference/ramp_fun.md)
  : Generate a within-stage survival ramp
