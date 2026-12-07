
# MPM

<!-- badges: start -->
<!-- badges: end -->

MPM provides tools for constructing and comparing age-structured matrix 
population models (MPMs). It implements three methods for handling 
age-structured stage duration — AAS, FAS, and "Unroll" (see Kendall et al. 2019 for details).

MPM supports variable stage durations, within-stage survival ramps, and adult 
senescence with a maximum age. For the recommended "Unroll" method it also 
returns the population growth rate (lambda) and lifetime replacement (R0) 
directly, without an eigen-decomposition.

## Installation

You can install the development version of MPM from [GitHub](https://github.com/) with:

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

Build a matrix from first-year survival, juvenile survival, adult survival, 
fecundity and the duration of the juvenile stage, then get lambda and R0:

``` r
library(MPM)
# Single juvenile stage, fixed duration
scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
                     fec=1.5, dur=9, ramp=FALSE)
    
mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
lambda_mpm(mat)   # 1.00742, same as popbio::lambda(mat)
r0_mpm(mat)       # lifetime replacement
```

Variable age at maturity, a survival ramp, and a maximum age:

``` r
scen2 <- gen_scen(
  fysurv = 0.45,
  jsurv  = data.frame(mean = 0.75, min = 0.5),                     # ramp from 0.5
  asurv  = data.frame(mean = 0.96, old_age = 60, max_age = 60),    # no survival past 60
  fec    = 1.5,
  dur    = data.frame(dur = 9, min = 6, max = 13),                 # mean 9, range 6-13
  ramp   = TRUE
)
mat2 <- do_unroll(scen2$fysurv, scen2$jsurv, scen2$asurv, scen2$fec, scen2$dur)
lambda_mpm(mat2)
```

All matrices assume a pre-breeding census: the youngest class is age 1, and 
first-year survival is part of the fertility term.

## Methods

- **Unroll** (`do_unroll()`): recommended method, converts stage parameters 
  into a full age-based Leslie matrix
- **AAS** (`do_aas()`): Asymptotic Age within Stage (Kendall et al. 2019), 
  with lambda solved exactly
- **FAS** (`do_fas()`): Flat Age within Stage — included for legacy 
  comparisons only, not recommended

## Other functions

- `gen_scen()` packages the inputs for the `do_*()` functions
- `lambda_mpm()` and `r0_mpm()` return lambda and R0 for a `do_unroll()` 
  matrix
- `vari_dur()` builds the distribution of a variable stage duration: the 
  maximum-entropy distribution with a given mean and standard deviation on a 
  range of durations
- `ramp_fun()` builds a within-stage survival ramp with a given mean

## Citations

Kendall, B.E., Fujiwara, M., Diaz-Lopez, J., Schneider, S., Voigt, J. and Wiesner, S., 2019. 
Persistent problems in the construction of matrix population models. 
Ecological modelling, 406, pp.33-43.  


