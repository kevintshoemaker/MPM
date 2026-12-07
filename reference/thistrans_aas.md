# Matrix entries for one juvenile stage (AAS method)

Internal helper. Splits the survival of a stage into the probability of
surviving and staying in the stage and the probability of surviving and
moving to the next stage.

## Usage

``` r
thistrans_aas(s, l, t)
```

## Arguments

- s:

  Numeric scalar. Survival of the focal stage.

- l:

  Numeric scalar. Population growth rate (lambda).

- t:

  Numeric scalar. Duration of the focal stage (years).

## Value

Numeric vector of length 2: `c(stay, transition)`, equal to
`c(s * (1 - gamma), s * gamma)`.
