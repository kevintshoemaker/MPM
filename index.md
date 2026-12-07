# MPM

MPM builds matrix population models from the information wildlife
ecologists usually have: first-year survival, juvenile survival, adult
survival, fecundity, and the age at maturity. It supports survival that
ramps up within a stage, variable age at maturity, fecundity that
changes with age, and adult senescence with a maximum age.

From the model it returns the population growth rate (lambda), lifetime
replacement (R0), generation time, the stable age distribution,
reproductive values, and the sensitivity of lambda to each input.

A worked introduction is in the vignette,
[`vignette("MPM")`](https://kevintshoemaker.github.io/MPM/articles/MPM.md),
and on the [package website](https://kevintshoemaker.github.io/MPM/).

## Installation

You can install the development version of MPM from
[GitHub](https://github.com/) with:

``` r

# install.packages("pak")
pak::pak("kevintshoemaker/MPM")
```

Or:

``` r

# install.packages("devtools")
devtools::install_github("kevintshoemaker/MPM")
```

## Example

Build a model from first-year survival, juvenile survival, adult
survival, fecundity and the duration of the juvenile stage:

``` r

library(MPM)
m <- mpm(fysurv=0.45, jsurv=0.75, asurv=0.96, fec=1.5, dur=9)
m
#> Matrix population model, pre-breeding census
#>   method: unroll, 10 age classes
#>   lambda                            1.0074
#>   lifetime replacement (R0)         1.2671
#>   generation time, stable (years)   30.245
#>   generation time, cohort (years)   34
#>   life expectancy at age 1 (years)  5.0768
```

`m` is an ordinary matrix (`m[, ]` shows the entries) and works with any
function that takes one. How much lambda responds to each input:

``` r

sens_mpm(m)
#>   parameter value  sensitivity  elasticity
#> 1       fys  0.45  0.074020007  0.03306367
#> 2       js1  0.75  0.399708036  0.29757307
#> 3        as  0.96  0.702426930  0.66936326
#> 4         f  1.50  0.022206002  0.03306367
#> 5        t1  9.00 -0.009920355 -0.08862560
```

A survival ramp, variable age at maturity, fecundity that rises with
age, and a maximum age:

``` r

m2 <- mpm(
  fysurv = 0.45,
  jsurv  = data.frame(mean = 0.75, min = 0.5),                     # ramp from 0.5
  asurv  = data.frame(mean = 0.96, old_age = 60, max_age = 60),    # no survival past 60
  fec    = data.frame(age = c(10, 25), fec = c(1, 2)),             # 1 at age 10, 2 from age 25
  dur    = data.frame(dur = 9, min = 6, max = 13)                  # mean 9, range 6-13
)
lambda_mpm(m2)    # 1.0023
r0_mpm(m2)        # 1.0687
gen_time_mpm(m2)  # 28.5
```

## Inputs

| Argument | Meaning |
|----|----|
| `fysurv` | first-year survival (birth to age 1) |
| `jsurv` | annual juvenile survival, one value per juvenile stage; or a data frame with `mean` and `min` for a survival ramp |
| `asurv` | annual adult survival; or a data frame with `mean`, `old_age` and `max_age` for senescence and a maximum age |
| `fec` | female offspring per adult female per year, before first-year survival; or a data frame with `age` and `fec` for fecundity that changes with age |
| `dur` | duration of each juvenile stage in years; or a data frame with `dur` (mean), `min`, `max` and optionally `sd` for variable durations; or a list with one `dur`/`prob` table per stage to give the distribution directly |
| `ramp` | when `jsurv` is a plain vector, whether survival ramps up within each stage |

Age at first reproduction is `sum(dur) + 1`.

## Assumptions and limitations

- **Pre-breeding census.** The youngest class is age 1. First-year
  survival is applied to fecundity, so the fertility entries of every
  matrix are `fec * fysurv`. Supply `fec` without first-year survival.
- **One reproductive stage.** Only the final (adult) stage reproduces.
  Fecundity can change with adult age.
- **Females only**, with annual time steps.

A post-breeding census option and more than one reproductive stage are
not implemented.

## Methods

- **Unroll**
  ([`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md),
  the default in
  [`mpm()`](https://kevintshoemaker.github.io/MPM/reference/mpm.md)):
  recommended method, converts stage parameters into a full age-based
  Leslie matrix
- **AAS**
  ([`do_aas()`](https://kevintshoemaker.github.io/MPM/reference/do_aas.md)):
  Asymptotic Age within Stage (Kendall et al. 2019), with lambda solved
  exactly
- **FAS**
  ([`do_fas()`](https://kevintshoemaker.github.io/MPM/reference/do_fas.md)):
  Flat Age within Stage, included for legacy comparisons only, not
  recommended

## Functions

- [`mpm()`](https://kevintshoemaker.github.io/MPM/reference/mpm.md)
  builds a model in one call and prints its summary.
  [`gen_scen()`](https://kevintshoemaker.github.io/MPM/reference/gen_scen.md)
  followed by
  [`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md),
  [`do_aas()`](https://kevintshoemaker.github.io/MPM/reference/do_aas.md)
  or
  [`do_fas()`](https://kevintshoemaker.github.io/MPM/reference/do_fas.md)
  does the same in two steps and returns a plain matrix.
- For a
  [`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md)
  matrix, without an eigen-decomposition:
  [`lambda_mpm()`](https://kevintshoemaker.github.io/MPM/reference/lambda_mpm.md)
  (growth rate),
  [`r0_mpm()`](https://kevintshoemaker.github.io/MPM/reference/r0_mpm.md)
  (lifetime replacement),
  [`gen_time_mpm()`](https://kevintshoemaker.github.io/MPM/reference/gen_time_mpm.md)
  (generation time),
  [`stable_age_mpm()`](https://kevintshoemaker.github.io/MPM/reference/stable_age_mpm.md)
  (stable age distribution),
  [`repro_value_mpm()`](https://kevintshoemaker.github.io/MPM/reference/repro_value_mpm.md)
  (reproductive values) and
  [`life_expect_mpm()`](https://kevintshoemaker.github.io/MPM/reference/life_expect_mpm.md)
  (life expectancy at age 1)
- [`sens_mpm()`](https://kevintshoemaker.github.io/MPM/reference/sens_mpm.md)
  gives the sensitivity and elasticity of lambda to each input
- [`vari_dur()`](https://kevintshoemaker.github.io/MPM/reference/vari_dur.md)
  builds the distribution of a variable stage duration: the
  maximum-entropy distribution with a given mean and standard deviation
  on a range of durations
- [`ramp_fun()`](https://kevintshoemaker.github.io/MPM/reference/ramp_fun.md)
  builds a within-stage survival ramp with a given mean

## Citations

Kendall, B.E., Fujiwara, M., Diaz-Lopez, J., Schneider, S., Voigt, J.
and Wiesner, S., 2019. Persistent problems in the construction of matrix
population models. Ecological modelling, 406, pp.33-43.
