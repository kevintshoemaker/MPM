# Survivorship and fertility schedule of an unrolled matrix

Internal helper. Reads survival from the subdiagonal and fertility from
the first row of a matrix built by
[`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md),
and stops if the matrix has any other non-zero entry apart from a
self-loop in the last class, or if age 1 reproduces.

## Usage

``` r
lxmx(mat)
```

## Arguments

- mat:

  Square numeric matrix from
  [`do_unroll()`](https://kevintshoemaker.github.io/MPM/reference/do_unroll.md).

## Value

A list with `c`, the products `l_x m_x` for ages `x = 1..n`; `a`, the
self-loop of the last class (0 if there is none); and `l`, survival from
age 1 to each age.
