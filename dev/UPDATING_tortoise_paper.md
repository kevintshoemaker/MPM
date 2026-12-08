# Updating the tortoise-paper code to the current MPM

For Kevin Loope and any coding agent working on the analysis bundle for
Loope, Hunter & Shoemaker, "Diagnosis for a declining tortoise: systematic bias
or extinction debt?" (`submission_bundle_v2`: `00_functions.R`,
`02_analysis.R`, `03_interspecific_figure.R`).

Last checked 2026-12-08 against MPM 0.3.0 (tag `v0.3.0`). This file lives in
the MPM repository (`dev/UPDATING_tortoise_paper.md`) and is updated with the
code. The submitted analysis ran on `beb5568`; the revised analysis ran on
`cb317d1`, which gives the same matrices as 0.3.0 for every scenario in the
paper. See "Pinning the MPM version" for what each reference contains.

## Short version

- **The bundle runs unchanged.** `gen_scen()` and `do_unroll()` keep the same
  arguments.
- **One set of numbers changes: the `ma = 7` rows of the eight
  variable-maturity scenarios**, where lambda rises by 0.001 to 0.004. The old
  code was silently using a mean age at maturity of about 7.12 there; the new
  code uses exactly 7 and warns. Details and options are below.
- **Everything else reproduces.** Fixed-maturity scenarios match the cache to
  5e-14, and variable-maturity scenarios at `ma` > 7 to 1.5e-7.
- **Two optional updates are worth making:** use `lambda_mpm()` in place of
  `popbio::lambda()` (about 50 times faster on a 120 x 120 matrix), and use
  `r0_mpm()` for lifetime replacement (R0), which the revision now reports.
- **Pin the MPM version** in the install line: `ref = "v0.3.0"`.

## Verification against the cached lambda grid

Each scenario in `make_scenario_fns()` was rebuilt with the current
`do_unroll()` and its lambda compared with the matching column of
`cache/data_lambdas.rds` (8,208 rows each).

| Scenarios | Rows | Largest difference from cache |
|---|---|---|
| `base`, `jr13`, `jr50`, `jr13_noants` | all | 2e-15 |
| `max100`, `max120`, `max120_noants`, `jr13_120`, `jr50_120` | all | 5e-14 |
| `vma20`, `both`, `both_120`, `both_noants`, `both_noants_120`, `vma20_120` | `ma` > 7 | 8e-9 |
| `vma50`, `vma50_120` | `ma` > 7 | 1.5e-7 |
| all eight variable-maturity scenarios | `ma` = 7 | 0.0026 to 0.0039 |

`Fa` (first row, last column of the `base` matrix) is identical.

The small differences at `ma` > 7 are not a change in the model. The old
`vari_dur()` used a general-purpose optimiser (`Rsolnp::solnp`) that stopped
slightly short of the optimum and gave slightly different answers on different
machines. The new one solves the same problem exactly.

## The change at `ma = 7`

For `ma = 7`, `make_var_dur()` returns `dur = 6, min = 6, max = 8` for both
`range = 0.2` and `range = 0.5`: the lower side is clamped by `hardmin`, and
the upper side is padded to give three values. A mean duration equal to the
minimum is only possible if every individual matures at exactly that duration,
so the requested spread (SD = 0.4) cannot be met.

| | Requested | Old `vari_dur(6, 6, 8)` | New `vari_dur(6, 6, 8)` |
|---|---|---|---|
| Mean juvenile duration | 6 | 6.118 | 6 |
| SD | 0.4 | 0.348 | 0 |
| Warning | | none | yes |

The old optimiser returned a distribution with the wrong mean and said
nothing. The new rule is: keep the requested mean, use the nearest attainable
spread, and warn. Here that means everyone matures at exactly 7, so at
`ma = 7` each variable-maturity scenario now equals its fixed-maturity
counterpart (`vma20` equals `base` to 2e-16).

Mean change in lambda across the `ma = 7` rows (new minus cache):

| Scenario | Mean change |
|---|---|
| `vma20`, `vma50`, `vma20_120`, `vma50_120` | +0.0023 |
| `both_noants`, `both_noants_120` | +0.0017 |
| `both`, `both_120` | +0.0010 |

Where it can matter:

- Any comparison of a variable-maturity scenario with a fixed-maturity one at
  `ma = 7`, such as the lambda-effect comparisons.
- Per-population lambdas in `run_pop_lambdas()` for populations whose `MA`
  rounds to 7.
- The heat maps are less exposed: `bubble_plotter()` and `cloud_plotter()`
  draw from `ma = 8` upward, though contours near the left edge may still be
  interpolated from the `ma = 7` rows.

What to do about it is a modelling choice for the authors:

1. Accept it: at `ma = 7` with `hardmin = 7`, maturity is fixed at 7. This
   is the literal reading of the inputs and needs no code change. The
   warning is shown once per session (`options(MPM.warn_once = FALSE)` shows
   it on every call).
2. Allow real variation at `ma = 7` by letting the range in `make_var_dur()`
   extend below `hardmin` (or above the mean on both sides), so the mean is no
   longer at the edge.
3. Drop `ma = 7` from the variable-maturity scenarios.

## What changed in MPM

Relevant to the paper:

- New `lambda_mpm(mat)`: lambda of a `do_unroll()` matrix from the Euler-Lotka
  equation `sum_x l_x m_x lambda^(-x) = 1`, without an eigen-decomposition.
  Agrees with `popbio::lambda()` to 7e-14 on the paper's fixed-duration
  matrices.
- New `r0_mpm(mat)`: lifetime replacement `R0 = sum_x l_x m_x` of a
  `do_unroll()` matrix. A last class with a self-loop (no maximum age) is
  summed as an infinite geometric tail.
- `vari_dur()` now solves for the maximum-entropy duration distribution
  exactly (it has the form `p_x ~ exp(a x + b x^2)`), handles unattainable
  requests as described above, and has a new `sdd` argument for the standard
  deviation. MPM no longer depends on `Rsolnp` or `memoise`. The
  `library(Rsolnp)` line in `02_analysis.R` is no longer needed for MPM.
- `do_unroll()` was rewritten internally and is about three times faster.

Added after `cb317d1`, and possibly useful for the revision:

- `gen_time_mpm(mat)`: generation time of a `do_unroll()` matrix, as the mean
  age of mothers at the stable age distribution (default) or for a cohort
  (`type = "cohort"`). For the reference inputs with maximum age 120 these
  are 88.4 and 45.7 years. With no maximum age and lambda below 1 the stable
  value is very large (731 years for the reference inputs), because lambda is
  only just above adult survival; use the cohort value or a maximum age.
- `sens_mpm(fys, js, as, f, t)`: sensitivity and elasticity of lambda to
  first-year, juvenile and adult survival, fecundity and age at maturity. For
  the reference inputs with maximum age 120 the elasticities are 0.011
  (first-year survival and fecundity), 0.192 (juvenile survival) and 0.796
  (adult survival).
- `stable_age_mpm()`, `repro_value_mpm()`, `life_expect_mpm()`, and `mpm()`,
  which builds a model in one call and prints these summaries.
- Fecundity can change with age (`fec` as a data frame with `age` and `fec`).

None of these changes any existing result.

Not used by the paper, listed so nothing is a surprise:

- `do_aas()` now solves for lambda exactly. Its matrices differ from the old
  ones by up to about 1e-6, and inputs that used to hang now return.
- `do_aas()` and `do_fas()` warn if `old_age`/`max_age` are supplied.
- `do_unroll()` bug fixes that only affect inputs the paper does not use:
  more than one juvenile stage (previously an error in R >= 4.2), survival
  ramps with three or more juvenile stages, a one-year juvenile stage, and
  variable durations with `min == max`.
- Inputs are now validated (survival between 0 and 1, positive durations,
  `old_age <= max_age`, `max_age` beyond the juvenile ages). All of the
  paper's inputs pass.
- MPM no longer imports `popbio`. The bundle already loads it itself.
- `dur` accepts a fourth column `sd` (the standard deviation of a variable
  duration) or a `dur`/`prob` table per stage, and survival ramps on stages
  with a non-integer mean duration are redefined. The paper uses neither.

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
  reported.
- `lambda_mpm()` accepts only matrices from `do_unroll()`. It stops with an
  error on anything else, including `do_aas()` and `do_fas()` matrices.
- Keep `library(popbio)` if anything else in the scripts uses it; search for
  other popbio calls before removing it.
- With both changes, building all 17 scenarios for the 8,208-row grid took
  about 75 seconds on the machine used for this check.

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

For a reproducible bundle, install the release the paper cites, MPM 0.3.0:

```r
devtools::install_github("kevintshoemaker/MPM", ref = "v0.3.0")
packageDescription("MPM")[c("Version", "RemoteRef", "RemoteSha")]   # record what was installed
```

The revised analysis was run on commit `cb317d1` (2026-12-06). All 17
scenarios of `make_scenario_fns()` over the full 8,208-row grid were run with
`cb317d1` and with 0.3.0 on 2026-12-08: lambda, the matrix dimension and the
sum of the matrix entries are bit-for-bit identical. Moving the install line
from `cb317d1` to `v0.3.0` therefore needs no rerun. The commits in between
add functions and the option of fecundity by age; they do not touch a result
for inputs that were already valid.

| Reference | What it is | Paper numbers |
|---|---|---|
| `beb5568` | the version the submitted analysis ran on | as submitted |
| `8b76508` | adds `lambda_mpm()`, `r0_mpm()`, exact `do_aas()` | as submitted |
| `99b5710` | the above plus the faster `do_unroll()` and its bug fixes | as submitted |
| `a045aae` | the above plus the exact `vari_dur()` | `ma = 7` variable-maturity rows change |
| `769c8a6` | the above plus input validation and revised help | same as `a045aae` |
| `cb317d1` | the version the revised analysis ran on: the above plus the `sd` column, duration tables and the ramp rule for non-integer durations | same as `a045aae` |
| `v0.3.0` | MPM 0.3.0, the release to cite: the above plus generation time and the other life-history outputs, `sens_mpm()`, `mpm()`, fecundity by age, the vignette and website | identical to `cb317d1` |

An unpinned install gives `v0.3.0` or later, and so the changed `ma = 7`
rows.

## Things to leave alone unless you mean to change results

- **Rounding of `ma` in `run_pop_lambdas()`** (`ma <- round(paramcloud$MA[i])`,
  about line 844). The comment there says a non-integer `dur` collapses the
  fecundity row. That is no longer true: `do_unroll()` accepts a non-integer
  `dur` and splits individuals between the two neighbouring integer durations.
  Removing the rounding is therefore possible, but it would change the
  per-population lambdas, so it is a modelling decision and not part of this
  update.
- **`make_var_dur()`**, apart from a deliberate decision about `ma = 7`.

## Spread of the variable-maturity scenarios (settled)

`vari_dur()` sets the standard deviation of the duration distribution to
**one fifth** of the range by default. The paper's supplement said one
quarter and was corrected to one fifth on 2026-12-07; the default stays. The
standard deviation can also be set from the bundle by adding an `sd` column
to the data frame `make_var_dur()` returns, but doing so changes every
variable-maturity column and the cache must then be rebuilt.

## Checklist for an agent applying this update

1. Install the pinned MPM version and run the reference check above.
2. Keep a copy of the existing `cache/data_lambdas.rds`.
3. Make optional updates 1 and 2 in `02_analysis.R`.
4. Delete the cache, rerun Section 5, and compare every `lam_*` column with
   the saved copy.

   ```r
   old <- readRDS("cache/data_lambdas_old.rds")$data
   new <- readRDS("cache/data_lambdas.rds")$data
   lam <- grep("^lam_", names(old), value = TRUE)
   k <- old$ma == 7
   sapply(lam, function(nm) max(abs(old[[nm]][!k] - new[[nm]][!k])))  # expect < 1e-6
   sapply(lam, function(nm) max(abs(old[[nm]][k]  - new[[nm]][k])))   # see below
   ```

   With an MPM version that includes the exact `vari_dur()`, the `ma = 7` rows
   of the eight variable-maturity columns differ by up to 0.004 and all other
   columns agree to 1e-6. With `99b5710` or earlier, every column agrees to
   1e-6. Investigate anything else.
5. Check that `r0_* < 1` matches `lam_* < 1` row by row for each scenario.
6. Update the install line and the bundle `README.md` to the pinned version.
7. Do not change scenario definitions or the rounding of `ma` as part of this
   update. Raise the `ma = 7` choice with the authors; do not pick one.
