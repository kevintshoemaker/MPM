# Discounted reproduction by age

Internal helper. Returns `w_x = l_x m_x lambda^(-x)` for a matrix from
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md),
with the last term summed over the infinite tail of a self-loop, and
`q = a / lambda`, the yearly discount within that tail.

## Usage

``` r
disc_repro(mat, lam)
```

## Arguments

- mat:

  Square numeric matrix from
  [`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md):
  fertility in the first row, survival on the subdiagonal and,
  optionally, a self-loop in the last class. Matrices from
  [`do_aas()`](https://kevintshoemaker.github.io/MPM/reference/do_aas.md)
  and
  [`do_fas()`](https://kevintshoemaker.github.io/MPM/reference/do_fas.md)
  are not accepted.

- lam:

  Numeric scalar. Growth rate to discount by (1 for a cohort).

## Value

A list with `w`, `q`, and the schedule `p` from
[`lxmx()`](https://kevintshoemaker.github.io/MPM/reference/lxmx.md).
