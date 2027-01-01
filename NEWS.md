# MPM (development version)

* New `summary()` method for projections: the share of runs extinct, or at
  or below a threshold, by year (in the year and at any time so far), the
  mean and spread of population size, and each run's time to the threshold;
  by parameter set with `by`, and for runs of several populations with
  `groups`. It needs the new `keep = "sizes"` of `project_from_rates()`, which
  stores the size of every population in every year.

* `project_step()` and `project_from_rates()` take a ceiling on the size of a
  population, `cap = list(total = TRUE, n = )`, for any model. Animals over
  the ceiling at the end of the year are removed at random, every animal
  equally likely, and returned as `removed`. `classes` in the list counts
  some classes only.

* New `draw_effects()` draws parameter values that stay fixed within a run,
  for uncertainty in the vital rates and for sensitivity analysis: plain
  draws, a Latin hypercube (`lhs = TRUE`) or whole rows of posterior or
  bootstrap draws (`draws`), with several runs of each parameter set
  (`each`). The new `fixed` argument of `year_effects()` carries them into
  every year.

* Catastrophes: new `vary_event()` is `TRUE` in the worst years of an
  effect, as often as asked, and `pop_cor` in `year_effects()` may be one
  value per effect, so an event can be regional beside local year effects.
  New `vary_unif()` spreads a value evenly over a range.

* New `year_effects()` draws good and bad years before a projection: a
  standard normal value for every year, population and named effect, with
  correlation among effects, among populations (one number or a matrix,
  within groups of rows) and between successive years. `vary_beta()`,
  `vary_lnorm()` and `vary_gamma()` turn the values into vital rates with a
  chosen mean and standard deviation between years, and `vary_from()` draws
  from a set of values such as yearly estimates. They are used in the
  formulas of a `vital_rates()` model.

* `project_step()` also returns `survivors`: the survivors of each class by
  the destination drawn for them, for rules that act on animals entering a
  class in the year.

* New vignette, "Rate tables and simulating populations"
  (`vignette("rate-tables")`): from vital rates to a rate table, projection
  with good and bad years, density dependence, ceilings, first-year steps
  and movement among populations.

* New `rate_table()` holds the vital rates of many populations, years or 
  replicates at once, with survival and transitions kept apart from 
  reproduction. It holds any stage-, size- or age-structured model: each 
  class lists the classes a survivor can move to, so growth can skip classes, 
  and newborns can be split among classes (for example by sex). 
  `rate_matrix()` returns the projection matrix of one rate set, whole or in 
  its two parts. `rates_from_matrix()` builds a rate table from matrices that 
  are already split into a survival/transition part and a reproduction part; 
  a matrix with the two added together is not accepted. This is groundwork 
  for stochastic projection and does not change any existing function.

* New `rates_aas()` is `do_aas()` for many populations, years or replicates 
  at once: a data frame with one row of vital rates per rate set in, a rate 
  table out. Each row gives the same matrix as `do_aas()`. An optional second 
  data frame of expected rates sets the fractions that move between stages, 
  so that yearly variation acts on survival and fecundity only.

* New `rates_unroll()` is `do_unroll()` for many populations, years or 
  replicates at once, with the same input table as `rates_aas()` plus 
  optional columns for survival ramps, variable stage durations, senescence 
  and a maximum age. Each row gives the same model as `do_unroll()`. All rate 
  sets share one set of age classes, and fecundity by age is given as one 
  shape that each row's fecundity multiplies.

* New `lambda_from_rates()` and `r0_from_rates()` give the growth rate and lifetime 
  replacement of every rate set in a rate table. Tables from `rates_unroll()` 
  and `rates_aas()` are solved all at once without an eigen-decomposition; 
  for `rates_unroll()` the results equal `lambda_mpm()` and `r0_mpm()`. Other 
  tables, such as size classes that can be skipped, are solved one rate set 
  at a time.

* New `vital_rates()` builds the input table for `rates_aas()` and 
  `rates_unroll()`. Each vital rate is given as numbers, or as a formula or 
  function of covariates such as temperature or density; without covariates 
  it returns a model that can be called each year with that year's 
  covariates. `check_vital_rates()` checks such a table and names the row 
  and column at fault.

* New `prob_from_logits()` turns logits into the probabilities of moving to 
  each destination class, with one destination named as the reference.

* New `project_step()` projects many populations one year from a rate 
  table, with whole animals: each animal has one fate, breeders, births and 
  first-year survivors are drawn in turn, and the events of the year are 
  returned with the new numbers. An optional ceiling on a class holds 
  arrivals back in the class they came from. `project_from_rates()` repeats it 
  over many years, with rates that are fixed, listed by year, or rebuilt 
  each year by a function of the year and the current numbers, which is how 
  climate and density enter.

* `project_step()` and `project_from_rates()` also take a ceiling on the number 
  of breeders, `cap = list(breeders = TRUE, n = )`, which works for any 
  model, including those with one class per year of age. Animals held back 
  survive like others of their class, or, with the new 
  `rates_unroll(by_breeding = TRUE)`, at juvenile survival. That option 
  keeps breeders and non-breeders of an age apart in the rate table without 
  changing the matrix or the growth rate.

* New `move_year()` moves whole animals among a few named populations: 
  each animal stays, moves to one other population or leaves. The 
  probabilities are given by route and class, as a data frame or an array. 
  Use it in the `after` step of `project_from_rates()`, which now also passes 
  the year's events to a function with a third argument, so recruits can be 
  moved apart from older animals.

* `rate_table()` gains `fys_steps`: first-year survival as named steps (for 
  example egg to hatching, hatching to age 1). `project_step()` draws the 
  steps in turn and returns the young alive after each; `project_from_rates()` 
  adds them to its yearly events. Matrices and growth rates use the product 
  and do not change.

* `rate_table()` gains `surv_repro`, the survival of animals that breed in 
  the year, for models in which survival depends on breeding. 
  `rate_matrix()`, `lambda_from_rates()` and `r0_from_rates()` use the average of the 
  two survival rates.
  In the projection this applies to every class with a breeding share, 
  including classes that leave no young of their own (males in a model of 
  both sexes).

* `do_unroll()` is now built on the same internal code as `rates_unroll()`. 
  Its results are unchanged.

* Kevin Loope is now an author of the package.

# MPM 0.3.0

## New features

* New vignette, "Getting started with MPM" (`vignette("MPM")`), and a package 
  website at <https://kevintshoemaker.github.io/MPM/>.

* New `mpm()` builds a model in one call from plain numbers and returns the 
  matrix with its inputs attached; printing it shows lambda, R0, generation 
  time and life expectancy, and `summary()` returns them. `sens_mpm()` accepts 
  the result directly.

* New `lambda_mpm()` returns lambda for a `do_unroll()` matrix by solving the 
  Euler-Lotka equation directly, without an eigen-decomposition (about 50 
  times faster than `popbio::lambda()` on a 120 x 120 matrix).
* New `r0_mpm()` returns lifetime replacement (R0) for a `do_unroll()` matrix.
* New `gen_time_mpm()` (generation time, stable or cohort), 
  `stable_age_mpm()` (stable age distribution), `repro_value_mpm()` 
  (reproductive values) and `life_expect_mpm()` (life expectancy at age 1) 
  for a `do_unroll()` matrix, all from the survivorship and fertility 
  schedule without an eigen-decomposition.
* `vari_dur()` gains `sdd`, the standard deviation of stage duration. The 
  default is unchanged (one fifth of the range).
* The stage-duration argument (`t` of the `do_*()` functions, `dur` of 
  `gen_scen()`) accepts an optional fourth column `sd`, the standard deviation 
  of a variable duration.
* The distribution of a stage duration can be given directly: `t` can be a 
  list with one element per juvenile stage, each a single number or a data 
  frame with columns `dur` and `prob`, such as the output of `vari_dur()`. 
  `do_aas()` and `do_fas()` use its mean.
* New `sens_mpm()` returns the sensitivity and elasticity of lambda to each 
  life-history input: first-year, juvenile and adult survival, fecundity, and 
  the duration of each juvenile stage.
* Fecundity can change with age in `do_unroll()`: `f` (`fec` in `gen_scen()`) 
  can be a data frame with columns `age` and `fec`, interpolated linearly 
  between the listed ages and constant beyond them.
* The warning about an unattainable standard deviation is now shown once per 
  session for each distinct case, so a loop over many scenarios is not 
  flooded. `options(MPM.warn_once = FALSE)` restores a warning on every call.

## Changes that affect results

* `do_aas()` now solves for lambda exactly, as the root of the Euler-Lotka 
  equation, instead of iterating to a tolerance of 1e-6. Matrix entries change 
  by up to about 1e-6 where the old loop converged. Inputs on which the old 
  loop oscillated or hung (long juvenile stage with juvenile survival above 
  adult survival) now return the correct matrix.
* `do_aas()`: the transition fraction when juvenile survival equals lambda is 
  now `1/t` (the correct limit) rather than 0.5.
* `vari_dur()` now finds the maximum-entropy duration distribution exactly. 
  With a fixed mean and variance that distribution is 
  `p_x proportional to exp(a x + b x^2)`, so only `a` and `b` are solved for, 
  by Newton's method, instead of optimising every probability with `Rsolnp`. 
  About 200 times faster. Probabilities differ from the previous ones by up to 
  about 3e-4 (the optimiser stopped short of the optimum); lambda from 
  `do_unroll()` changes by less than 1e-6.
* `vari_dur()` now warns when the requested standard deviation is not 
  attainable with the requested mean (for example a mean equal to the 
  minimum), keeps the mean and uses the nearest attainable spread. Previously 
  it silently returned a distribution with a different mean. A mean outside 
  the range is now an error.
* `do_unroll()`: with three or more juvenile stages, the survival ramp of the 
  third and later stages was placed at the ages of stage 2, leaving those 
  stages at a constant survival. Each ramp now starts at the first age of its 
  own stage. Results with one or two juvenile stages are unchanged.
* `vari_dur()` now returns a single duration with probability 1 when the 
  minimum and maximum are equal. Previously `do_unroll()` returned a matrix 
  in which no individual matured when the first juvenile stage had a fixed 
  duration and another stage was variable or non-integer.
* `do_unroll()`: a survival ramp on a stage whose mean duration is not a whole 
  number, or which follows such a stage, is now defined. The ramp of a stage 
  covers the ages from the end of the previous stage for the mean duration of 
  the stage, and the mean is matched over the whole ages in that span. 
  Previously the ramp was fitted to the wrong number of years, or, when the 
  stage started part-way through a year, not applied at all. Ramps on stages 
  with whole-number mean durations are unchanged.
* `ramp_fun()` now stops if `y` is not a whole number of at least 2.

## Bug fixes and other changes

* `do_unroll()` no longer errors when there is more than one juvenile stage 
  (R >= 4.2), or for a single one-year juvenile stage.
* `do_unroll()` was rewritten on plain vectors and is about three times 
  faster; its results are unchanged.
* `do_aas()` and `do_fas()` now warn when `old_age` and `max_age` are supplied, 
  since both methods ignore them.
* Inputs are checked more thoroughly. Survival rates outside 0 to 1, negative 
  fecundity, non-positive durations, a mean duration outside its minimum and 
  maximum, different numbers of rows in `js` and `t`, and `old_age` and 
  `max_age` that are not whole numbers with `old_age <= max_age` and `max_age` 
  beyond the last juvenile age are now errors with a clear message.
* The package no longer has any required dependencies: `Rsolnp` and `memoise` 
  are no longer used, and `popbio` is now only suggested (it is used in the 
  tests).
* Documentation was revised throughout.

# MPM 0.2.0

* Reimagined `do_unroll()` to allow survival ramp to start at the previous 
  stage's survival rate OR at a user-specified minimum value.
* Added `ramp_fun()` as an exported function with full documentation.

# MPM 0.1.0

* Initial implementation of `do_unroll()` with ramp using maximum entropy 
  distribution, monotonically increasing or decreasing between fixed 
  min and max survival with fixed mean.
* Implemented `do_aas()`, `do_fas()`, and supporting functions.
