# AAS transition fraction

Internal helper. Computes `gamma`, the fraction of the survivors of a
stage that move on to the next stage each year, under the asymptotic
age-within-stage (AAS) method of Kendall et al. (2019):
`gamma = x^(t-1) (1 - x) / (1 - x^t)`, where `x = s / lambda`. When
`x = 1` the limit `1/t` is returned.

## Usage

``` r
gamma_aas(s, l, t)
```

## Arguments

- s:

  Numeric scalar. Survival rate for the focal stage.

- l:

  Numeric scalar. Population growth rate (lambda).

- t:

  Numeric scalar. Duration of the focal stage (years).

## Value

Numeric scalar. The fraction of survivors that transition to the next
stage.

## References

Kendall, B.E., Fujiwara, M., Diaz-Lopez, J., Schneider, S., Voigt, J.
and Wiesner, S., 2019. Persistent problems in the construction of matrix
population models. *Ecological modelling*, 406, pp.33-43.
