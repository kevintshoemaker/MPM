# Warn once per session

Internal. Issues a warning the first time a given message occurs in a
session and stays silent afterwards, so that a loop over many scenarios
is not flooded. Set `options(MPM.warn_once = FALSE)` to warn every time.

## Usage

``` r
warn_once(...)
```

## Arguments

- ...:

  Pieces of the message, pasted together.

## Value

Invisibly `NULL`.
