# Updating the tortoise-paper code to the current MPM

For Kevin Loope and any coding agent working on the analysis bundle for
Loope, Hunter & Shoemaker, "Diagnosis for a declining tortoise: systematic bias
or extinction debt?" (`submission_bundle_v2`: `00_functions.R`,
`02_analysis.R`, `03_interspecific_figure.R`).

Written 2026-12-06 against MPM commit `99b5710` (branch `unroll-cleanup`).
MPM `main` is at `8b76508`; the submitted analysis ran on `beb5568`.

## Short version

- **Nothing in the bundle has to change.** `gen_scen()` and `do_unroll()` keep
  the same arguments and return the same matrices for every scenario the paper
  uses.
- **No number in the paper changes.** All 17 `lam_*` columns of
  `cache/data_lambdas.rds` (8,208 rows each) were recomputed with the current
  MPM; see the table below.
- **Two optional updates are worth making:** use `lambda_mpm()` in place of
  `popbio::lambda()` (about 50 times faster on a 120 x 120 matrix), and use
  `r0_mpm()` for lifetime replacement (R0), which the revision now reports.
- **Pin the MPM version** in the install line once a release tag exists.

## Verification against the cached lambda grid

Each scenario in `make_scenario_fns()` was rebuilt with the current
`do_unroll()` and its lambda compared with the cached column.

| Scenarios | Largest difference from cache |
|---|---|
| `base`, `jr13`, `jr50`, `jr13_noants` | 2e-15 |
| `max100`, `max120`, `max120_noants`, `jr13_120`, `jr50_120` | 5e-14 |
| `vma20`, `both`, `both_120`, `both_noants`, `both_noants_120`, `vma20_120` | 2e-8 |
| `vma50`, `vma50_120` | 2.4e-7 |

`Fa` (first row, last column of the `base` matrix) is identical.

The differences in the variable-maturity scenarios do not come from the MPM
changes. The original code (`beb5568`) run on the same machine gives matrices
identical to the current code and the same 2.4e-7 difference from the cache.
They come from the numerical optimiser inside `vari_dur()`
(`Rsolnp::solnp`, version 2.0.1 here), which converges to slightly different
values on different machines or package versions. Expect agreement to about
1e-6 in those columns, not to machine precision.

## What changed in MPM

Relevant to the paper:

- New `lambda_mpm(mat)`: lambda of a `do_unroll()` matrix from the Euler-Lotka
  equation `sum_x l_x m_x lambda^(-x) = 1`, without an eigen-decomposition.
  Agrees with `popbio::lambda()` to 7e-14 on the paper's fixed-duration
  matrices.
- New `r0_mpm(mat)`: lifetime replacement `R0 = sum_x l_x m_x` of a
  `do_unroll()` matrix. A last class with a self-loop (no maximum age) is
  summed as an infinite geometric tail.
- `do_unroll()` was rewritten internally and is about three times faster.
  Output is identical for all inputs the paper uses.

Not used by the paper, listed so nothing is a surprise:

- `do_aas()` now solves for lambda exactly. Its matrices differ from the old
  ones by up to about 1e-6, and inputs that used to hang now return.
- `do_aas()` and `do_fas()` warn if `old_age`/`max_age` are supplied.
- `do_unroll()` bug fixes that only affect inputs the paper does not use:
  more than one juvenile stage (previously an error in R >= 4.2), survival
  ramps with three or more juvenile stages, a one-year juvenile stage, and
  variable durations with `min == max`. `make_var_dur()` in `00_functions.R`
  always pads the range to at least three values, so the last of these is
  never reached.

## Optional update 1: `lambda_mpm()` for speed

Two calls in `02_analysis.R` take the eigenvalue of an MPM matrix.

Section 5, main loop (about line 418):

```r
# before
data[[paste0("lam_", nm)]][i] <- lambda(mats[[nm]])
# after
data[[paste0("lam_", nm)]][i] <- lambda_mpm(mats[[nm]])
```

Section 9, `run_pop_lambdas()` (about line 847):

```r
# before
lambda(scen[[nm]](Sj_fixed, Sa_fixed, fec, ma))
# after
lambda_mpm(scen[[nm]](Sj_fixed, Sa_fixed, fec, ma))
```

Notes:

- Results agree with `popbio::lambda()` far below the precision of anything
  reported, so the cache does not need to be rebuilt for this change alone.
- `lambda_mpm()` accepts only matrices from `do_unroll()`. It stops with an
  error on anything else, including `do_aas()` and `do_fas()` matrices.
- Keep `library(popbio)` if anything else in the scripts uses it; search for
  other popbio calls before removing it.
- With both changes, building all 17 scenarios for the 8,208-row grid took
  about 70 seconds on the machine used for this check. Almost all of that is
  now `do_unroll()`, not the eigenvalue.

## Optional update 2: R0 from `r0_mpm()`

To store R0 alongside lambda in the main loop:

```r
# initialise, next to the lam_ columns
for (nm in names(scenarios)) data[[paste0("r0_", nm)]] <- NA_real_

# inside the row loop, next to the lambda line
data[[paste0("r0_", nm)]][i] <- r0_mpm(mats[[nm]])
```

Then either delete `cache/data_lambdas.rds`, or extend the cache check in
Section 5 so that it also requires the `r0_` columns:

```r
} else if (!all(c(paste0("lam_", names(scenarios)),
                  paste0("r0_",  names(scenarios))) %in% names(cache$data))) {
```

What R0 means here: MPM matrices use a pre-breeding census, with first-year
survival folded into fertility (`F = f * fys`). `r0_mpm()` therefore returns
the expected number of female offspring surviving to age 1 produced by a
female aged 1 over the rest of her life. `R0 < 1` exactly when `lambda < 1`.

Reference values to check an installation (`fysurv = 0.13`, `fec = 0.85`,
`jsurv = 0.75`, `dur = 17`, adult survival 0.97):

| Quantity | Maximum age 120 | No maximum age |
|---|---|---|
| `lambda_mpm()` | 0.946873 | 0.971361 |
| `r0_mpm()` | 0.026486 (1/R0 = 37.8) | 0.027687 |

```r
library(MPM)
s <- gen_scen(fysurv = 0.13, jsurv = 0.75,
              asurv = data.frame(mean = 0.97, old_age = 120, max_age = 120),
              fec = 0.85, dur = 17, ramp = FALSE)
m <- do_unroll(s$fysurv, s$jsurv, s$asurv, s$fec, s$dur)
lambda_mpm(m)   # 0.946873
r0_mpm(m)       # 0.026486
```

## Pinning the MPM version

The install line in `02_analysis.R` and the bundle `README.md` installs
whatever is on `main`:

```r
devtools::install_github("kevintshoemaker/MPM")
```

For a reproducible bundle, install a fixed reference instead. No release tag
exists yet; Kevin Shoemaker will create one for the paper to cite. Until then
a commit hash works:

```r
devtools::install_github("kevintshoemaker/MPM", ref = "8b76508")   # current main
```

| Reference | What it is |
|---|---|
| `beb5568` | the version the submitted analysis ran on; no `lambda_mpm()` or `r0_mpm()` |
| `8b76508` | current `main`: adds `lambda_mpm()`, `r0_mpm()`, exact `do_aas()` |
| `99b5710` | branch `unroll-cleanup`, not yet merged: faster `do_unroll()` and the bug fixes listed above |

Replace the hash with the tag name once it exists, and cite that tag in the
paper.

## Things to leave alone unless you mean to change results

- **Rounding of `ma` in `run_pop_lambdas()`** (`ma <- round(paramcloud$MA[i])`,
  about line 844). The comment there says a non-integer `dur` collapses the
  fecundity row. That is no longer true: `do_unroll()` accepts a non-integer
  `dur` and splits individuals between the two neighbouring integer durations.
  Removing the rounding is therefore possible, but it would change the
  per-population lambdas, so it is a modelling decision and not part of this
  update.
- **`make_var_dur()`**. It still produces valid input. Do not simplify the
  padding to three values; `vari_dur()` needs at least three durations for the
  optimiser.

## Open question on the variable-maturity scenarios

`vari_dur()` sets the standard deviation of the duration distribution to
**one fifth** of the range (`(max - min) / 5`), while the starting values for
the optimiser use one quarter and the paper's supplement is understood to
describe it as one quarter of the range. The code has not been changed, so the
`vma*` and `both*` results are what they were. Either the supplement text or
the code should be brought into line before resubmission; Kevin Shoemaker is
deciding which. If the code changes, every variable-maturity column will
change and the cache must be rebuilt.

## Checklist for an agent applying this update

1. Install the pinned MPM version and run the reference check above.
2. Keep a copy of the existing `cache/data_lambdas.rds`.
3. Make optional updates 1 and 2 in `02_analysis.R`.
4. Delete the cache, rerun Section 5, and compare every `lam_*` column with
   the saved copy. Accept differences up to 1e-6; investigate anything larger.

   ```r
   old <- readRDS("cache/data_lambdas_old.rds")$data
   new <- readRDS("cache/data_lambdas.rds")$data
   lam <- grep("^lam_", names(old), value = TRUE)
   sapply(lam, function(nm) max(abs(old[[nm]] - new[[nm]])))
   ```
5. Check that `r0_*  < 1` matches `lam_* < 1` row by row for each scenario.
6. Update the install line and the bundle `README.md` to the pinned version.
7. Do not change scenario definitions, `make_var_dur()`, or the rounding of
   `ma` as part of this update.
