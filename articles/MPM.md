# Getting started with MPM

MPM builds a matrix population model from the information wildlife
ecologists usually have:

- survival in the first year of life,
- annual survival of juveniles,
- annual survival of adults,
- fecundity, and
- how long the juvenile stage lasts (the age at maturity).

It then reports the population growth rate (lambda), lifetime
replacement (R0), generation time and related results, and shows how
strongly lambda depends on each input.

``` r

library(MPM)
```

## A first model

Take a long-lived reptile. Hatchlings survive their first year with
probability 0.45. Juveniles survive each year with probability 0.75 and
stay juvenile for 9 years. Adults survive each year with probability
0.96 and produce 1.5 female offspring per year.

``` r

m <- mpm(fysurv = 0.45, jsurv = 0.75, asurv = 0.96, fec = 1.5, dur = 9)
m
#> Matrix population model, pre-breeding census
#>   method: unroll, 10 age classes
#>   lambda                            1.0074
#>   lifetime replacement (R0)         1.2671
#>   generation time, stable (years)   30.245
#>   generation time, cohort (years)   34
#>   life expectancy at age 1 (years)  5.0768
```

Lambda is just above 1, so this population grows slowly, by about 0.7% a
year. R0 is the number of daughters, counted at age 1, that a female
aged 1 can expect to leave over her life. Lambda is above 1 exactly when
R0 is.

`summary(m)` returns the same numbers as a named vector, and each has
its own function:

``` r

lambda_mpm(m)
#> [1] 1.00742
r0_mpm(m)
#> [1] 1.267054
gen_time_mpm(m)
#> [1] 30.24467
```

## What the matrix looks like

`m` is an ordinary matrix with one class per year of age. The package
calls this “unrolling” the juvenile stage: instead of one juvenile class
that individuals leave at some average rate, there is one class for each
of the 9 juvenile years, followed by a single adult class.

``` r

dim(m)
#> [1] 10 10
round(m[, ], 3)
#>       [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10]
#>  [1,] 0.00 0.00 0.00 0.00 0.00 0.00 0.00 0.00 0.00 0.675
#>  [2,] 0.75 0.00 0.00 0.00 0.00 0.00 0.00 0.00 0.00 0.000
#>  [3,] 0.00 0.75 0.00 0.00 0.00 0.00 0.00 0.00 0.00 0.000
#>  [4,] 0.00 0.00 0.75 0.00 0.00 0.00 0.00 0.00 0.00 0.000
#>  [5,] 0.00 0.00 0.00 0.75 0.00 0.00 0.00 0.00 0.00 0.000
#>  [6,] 0.00 0.00 0.00 0.00 0.75 0.00 0.00 0.00 0.00 0.000
#>  [7,] 0.00 0.00 0.00 0.00 0.00 0.75 0.00 0.00 0.00 0.000
#>  [8,] 0.00 0.00 0.00 0.00 0.00 0.00 0.75 0.00 0.00 0.000
#>  [9,] 0.00 0.00 0.00 0.00 0.00 0.00 0.00 0.75 0.00 0.000
#> [10,] 0.00 0.00 0.00 0.00 0.00 0.00 0.00 0.00 0.75 0.960
```

Three things to notice:

- **Survival is on the diagonal below the main one.** Each juvenile age
  survives to the next with probability 0.75.
- **Adults stay adults.** The bottom-right entry, 0.96, is adult
  survival.
- **Fertility is fecundity times first-year survival**, `1.5 * 0.45`.
  The model uses a *pre-breeding census*: the population is counted just
  before breeding, so the youngest animals counted are one year old, and
  a newborn has to survive its first year to be counted at all. Supply
  `fec` without first-year survival; the package multiplies the two.

Age at first reproduction is the juvenile duration plus one, here 10.

## Adding realism

Each input can be a plain number, as above, or a small data frame that
switches on an optional feature.

### Survival that improves with age

Juvenile survival usually rises as animals grow. Giving `jsurv` a `min`
column makes survival ramp up within the stage, from `min` toward adult
survival, while keeping the stage mean at `mean`.

``` r

m_ramp <- mpm(fysurv = 0.45,
              jsurv  = data.frame(mean = 0.75, min = 0.5),
              asurv  = 0.96, fec = 1.5, dur = 9)
surv_by_age <- function(mat) mat[cbind(2:nrow(mat), 1:(nrow(mat) - 1))]
plot(1:9, surv_by_age(m_ramp), type = "b", ylim = c(0.4, 1),
     xlab = "Age", ylab = "Annual survival")
lines(1:9, surv_by_age(m), type = "b", lty = 2)
legend("bottomright", c("ramp", "constant"), lty = 1:2, bty = "n")
```

![Annual survival by age: rising from 0.5 with a ramp, flat at 0.75
without.](MPM_files/figure-html/unnamed-chunk-5-1.png)

With `jsurv = 0.75` and `ramp = TRUE` the ramp starts from first-year
survival instead of a minimum you choose.

The two models have the same mean juvenile survival but different growth
rates, because low survival early in life removes more animals before
they can breed:

``` r

c(constant = lambda_mpm(m), ramp = lambda_mpm(m_ramp))
#> constant     ramp 
#> 1.007420 1.002018
```

### Variable age at maturity

Not every animal matures at the same age. Give `dur` a mean, a minimum
and a maximum:

``` r

m_var <- mpm(fysurv = 0.45, jsurv = 0.75, asurv = 0.96, fec = 1.5,
             dur = data.frame(dur = 9, min = 6, max = 13))
dim(m_var)
#> [1] 14 14
```

The matrix now has a class for every age up to the latest possible age
at maturity, and at ages 7 to 13 each class is a mix of juveniles and
adults. The spread of durations is the most even (“maximum-entropy”)
distribution with the requested mean and a standard deviation of one
fifth of the range.
[`vari_dur()`](https://kevintshoemaker.github.io/MPM/reference/vari_dur.md)
shows it:

``` r

d <- vari_dur(meand = 9, mind = 6, maxd = 13)
plot(d$dur, d$prob, type = "h", lwd = 3,
     xlab = "Juvenile duration (years)", ylab = "Probability")
```

![Probability of each juvenile duration from 6 to 13 years, peaking at
9.](MPM_files/figure-html/unnamed-chunk-8-1.png)

To choose the standard deviation yourself, add an `sd` column to `dur`.
To supply your own distribution, pass a table of durations and
probabilities:

``` r

my_dist <- data.frame(dur = 7:10, prob = c(0.1, 0.4, 0.3, 0.2))
lambda_mpm(mpm(fysurv = 0.45, jsurv = 0.75, asurv = 0.96, fec = 1.5,
               dur = list(my_dist)))
#> [1] 1.012443
```

### A maximum age, and senescence

By default adults survive at the same rate for ever, so a few live to
implausible ages. Giving `asurv` an `old_age` and a `max_age` makes
survival decline in a straight line from `old_age` to zero at `max_age`.
Setting the two equal gives constant survival with a hard cut-off.

``` r

m_max <- mpm(fysurv = 0.45, jsurv = 0.75, fec = 1.5, dur = 9,
             asurv = data.frame(mean = 0.96, old_age = 60, max_age = 60))
m_sen <- mpm(fysurv = 0.45, jsurv = 0.75, fec = 1.5, dur = 9,
             asurv = data.frame(mean = 0.96, old_age = 40, max_age = 60))
c(no_limit = lambda_mpm(m), max_60 = lambda_mpm(m_max), senescence = lambda_mpm(m_sen))
#>   no_limit     max_60 senescence 
#>  1.0074199  1.0039299  0.9990269
```

Adults are now followed by age, so these matrices have 60 classes.

### Fecundity that changes with age

Where older, larger females lay more eggs, give `fec` as a table by age.
Fecundity is interpolated between the ages listed and stays constant
beyond them. Here it rises from 1 at age 10 to 2 at age 25:

``` r

m_fec <- mpm(fysurv = 0.45, jsurv = 0.75, asurv = 0.96, dur = 9,
             fec = data.frame(age = c(10, 25), fec = c(1, 2)))
plot(1:nrow(m_fec), m_fec[1, ] / 0.45, type = "s",
     xlab = "Age", ylab = "Fecundity")
```

![Fecundity by age: zero before age 10, rising from 1 at age 10 to 2 at
age 25.](MPM_files/figure-html/unnamed-chunk-11-1.png)

All of these can be combined in one call.

## What the model tells you

### Age structure and reproductive value

The stable age distribution is the share of each age class once the
population has settled to growing at lambda. The reproductive value is
how much an individual of each age contributes to future growth,
relative to a one-year-old.

``` r

op <- par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
barplot(stable_age_mpm(m), names.arg = c(1:9, "adult"), las = 2,
        ylab = "Proportion", main = "Stable age distribution")
plot(repro_value_mpm(m), type = "b", xaxt = "n", xlab = "",
     ylab = "Relative to age 1", main = "Reproductive value")
axis(1, at = 1:10, labels = c(1:9, "adult"), las = 2)
```

![Left: stable age distribution, declining with age, with adults the
largest class. Right: reproductive value, rising with age to about 14
for adults.](MPM_files/figure-html/unnamed-chunk-12-1.png)

``` r

par(op)
```

Adults make up nearly a third of this population, and one adult is worth
about fourteen one-year-olds.

### Generation time

[`gen_time_mpm()`](https://kevintshoemaker.github.io/MPM/reference/gen_time_mpm.md)
gives the mean age of mothers, in two versions. The “stable” one
averages over the mothers present in a population at its stable age
distribution. The “cohort” one follows a single cohort through life.

``` r

c(stable = gen_time_mpm(m), cohort = gen_time_mpm(m, type = "cohort"))
#>   stable   cohort 
#> 30.24467 34.00000
```

The two agree when lambda is 1. A word of caution: in a *declining*
population with no maximum age, the stable value can be enormous,
because the population comes to be dominated by very old adults. The
cohort value, or a model with a maximum age, is then the more useful
number.

### Which inputs matter most?

[`sens_mpm()`](https://kevintshoemaker.github.io/MPM/reference/sens_mpm.md)
changes each input slightly and reports the effect on lambda.

``` r

s <- sens_mpm(m)
s
#>   parameter value  sensitivity  elasticity
#> 1       fys  0.45  0.074020007  0.03306367
#> 2       js1  0.75  0.399708036  0.29757307
#> 3        as  0.96  0.702426930  0.66936326
#> 4         f  1.50  0.022206002  0.03306367
#> 5        t1  9.00 -0.009920355 -0.08862560
```

- `sensitivity` is the change in lambda per unit change in the input.
  For the stage duration (`t1`) it is the change per extra juvenile
  year.
- `elasticity` is the proportional version: the percentage change in
  lambda for a one percent change in the input. Elasticities can be
  compared across inputs.

``` r

barplot(s$elasticity, names.arg = c("first-year\nsurvival", "juvenile\nsurvival",
                                   "adult\nsurvival", "fecundity", "juvenile\nduration"),
        ylab = "Elasticity of lambda", cex.names = 0.8)
abline(h = 0)
```

![Elasticity of lambda to each input; adult survival is by far the
largest, juvenile duration is
negative.](MPM_files/figure-html/unnamed-chunk-15-1.png)

As is typical of long-lived animals, lambda depends far more on adult
survival than on anything else. First-year survival and fecundity always
have the same elasticity, because only their product enters the model.

## Exploring a range of values

Because the calculations are fast, it is practical to map lambda over
uncertain inputs. Here adult survival and age at maturity both vary:

``` r

asurv <- seq(0.90, 0.99, by = 0.01)
dur   <- 5:15
lam <- outer(asurv, dur, Vectorize(function(a, d)
  lambda_mpm(mpm(fysurv = 0.45, jsurv = 0.75, asurv = a, fec = 1.5, dur = d))))
filled.contour(asurv, dur + 1, lam, xlab = "Adult survival",
               ylab = "Age at first reproduction", key.title = title("lambda"),
               plot.axes = { axis(1); axis(2); contour(asurv, dur + 1, lam, levels = 1,
                                                       add = TRUE, lwd = 2, drawlabels = FALSE) })
```

![Contour map of lambda against adult survival and age at first
reproduction, with the lambda = 1
line.](MPM_files/figure-html/unnamed-chunk-16-1.png)

The heavy line is lambda = 1: populations above and to the left of it
decline.

## Why “unroll”? A comparison of methods

The classic way to build a stage-based model keeps one juvenile class
and moves a fixed share of it, one in nine here, into the adult class
each year. MPM calls this the “flat age-within-stage” (FAS) method. It
assumes that all ages within the stage are equally common, which is
rarely true, and it can badly overestimate growth. Kendall et al. (2019)
describe the problem and a corrected stage-based method, “asymptotic
age-within-stage” (AAS). Unrolling avoids the problem altogether.

``` r

aas <- mpm(fysurv = 0.45, jsurv = 0.75, asurv = 0.96, fec = 1.5, dur = 9, method = "aas")
fas <- suppressWarnings(
       mpm(fysurv = 0.45, jsurv = 0.75, asurv = 0.96, fec = 1.5, dur = 9, method = "fas"))
c(unroll = summary(m)[["lambda"]], aas = summary(aas)[["lambda"]], fas = summary(fas)[["lambda"]])
#>  unroll     aas     fas 
#> 1.00742 1.00742 1.09219
```

The unrolled and AAS models agree. The FAS model says the population
grows by 9% a year when it actually grows by less than 1%. It is
included only so that older analyses can be reproduced, and it warns
whenever it is used.

The AAS method gives the right lambda with a much smaller matrix, but it
cannot represent survival ramps, variable age at maturity, a maximum
age, or fecundity by age. Use the default unless you need a stage-based
matrix.

## The two-step interface

[`mpm()`](https://kevintshoemaker.github.io/MPM/reference/mpm.md) is a
convenience wrapper. The same model can be built in two steps, which
return a plain matrix with no class attached:

``` r

scen <- gen_scen(fysurv = 0.45, jsurv = 0.75, asurv = 0.96, fec = 1.5,
                 dur = 9, ramp = FALSE)
mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
lambda_mpm(mat)
#> [1] 1.00742
```

## Assumptions to keep in mind

- **Pre-breeding census.** The youngest class is age 1, and first-year
  survival is part of fertility.
- **One reproductive stage.** There can be several juvenile stages, each
  with its own survival and duration, but only the final, adult stage
  breeds.
- **Females only, annual time steps.**
- **No density dependence or random variation.** Lambda is the long-run
  growth rate if the inputs stay as they are.

## Reference

Kendall, B.E., Fujiwara, M., Diaz-Lopez, J., Schneider, S., Voigt, J.
and Wiesner, S. (2019). Persistent problems in the construction of
matrix population models. *Ecological Modelling*, 406, 33-43.
