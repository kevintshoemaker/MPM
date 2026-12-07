# MPM: Matrix Population Models for Stage-Structured Populations in R

Provides tools for constructing and comparing age- and stage-based
matrix population models (MPMs). Implements three methods for handling
stage duration, when stages are defined in terms of age:

## Details

- **Unroll**
  ([`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)):
  converts age-based stages into a full age-based Leslie matrix,
  supporting variable stage durations, within-stage survival ramps,
  fecundity that changes with age, and adult senescence with a maximum
  age. This is the recommended method.

- **AAS** (Asymptotic Age-within-Stage;
  [`do_aas()`](https://kevintshoemaker.github.io/MPM/reference/do_aas.md)):
  the stage-based method described by Kendall et al. (2019), with lambda
  solved exactly.

- **FAS** (Flat Age-within-Stage;
  [`do_fas()`](https://kevintshoemaker.github.io/MPM/reference/do_fas.md)):
  simple but biased method, included for legacy comparisons.

[`mpm()`](https://kevintshoemaker.github.io/MPM/reference/mpm.md) builds
a model in one call and prints its summary. For matrices from
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md),
[`lambda_mpm()`](https://kevintshoemaker.github.io/MPM/reference/lambda_mpm.md)
returns the population growth rate,
[`r0_mpm()`](https://kevintshoemaker.github.io/MPM/reference/r0_mpm.md)
the lifetime replacement rate (R0),
[`gen_time_mpm()`](https://kevintshoemaker.github.io/MPM/reference/gen_time_mpm.md)
the generation time,
[`stable_age_mpm()`](https://kevintshoemaker.github.io/MPM/reference/stable_age_mpm.md)
the stable age distribution,
[`repro_value_mpm()`](https://kevintshoemaker.github.io/MPM/reference/repro_value_mpm.md)
the reproductive values and
[`life_expect_mpm()`](https://kevintshoemaker.github.io/MPM/reference/life_expect_mpm.md)
the life expectancy, all without an eigen-decomposition.
[`sens_mpm()`](https://kevintshoemaker.github.io/MPM/reference/sens_mpm.md)
gives the sensitivity and elasticity of lambda to each input.
[`gen_scen()`](https://kevintshoemaker.github.io/MPM/reference/gen_scen.md)
packages the inputs,
[`ramp_fun()`](https://kevintshoemaker.github.io/MPM/reference/ramp_fun.md)
builds survival ramps, and
[`vari_dur()`](https://kevintshoemaker.github.io/MPM/reference/vari_dur.md)
builds the distribution of a variable stage duration.

All methods assume a **pre-breeding census** model.

## References

Kendall, B.E., Fujiwara, M., Diaz-Lopez, J., Schneider, S., Voigt, J.
and Wiesner, S., 2019. Persistent problems in the construction of matrix
population models. *Ecological modelling*, 406, pp.33-43.

## See also

Useful links:

- <https://kevintshoemaker.github.io/MPM/>

- <https://github.com/kevintshoemaker/MPM>

- Report bugs at <https://github.com/kevintshoemaker/MPM/issues>

## Author

**Maintainer**: Kevin Shoemaker <kevintshoemaker@gmail.com>
