# Using MPM's rate tables in the tortoise range-wide PVA

Notes for Kevin Loope and for whoever next works on the tortoise simulation
(`001_00_simulation_functions_v3.R`). Written 2026-12-24 against MPM
`0.3.0.9000` on the branch `pva-extension` and the tortoise code as it stood on
2026-12-17. Nothing in the tortoise folder was changed; the test below ran on a
copy held in memory.

## Summary

`MPM::rates_aas()` now does what the tortoise model's own `do_aas_exact_vec()`
does: it turns one row of vital rates per grid cell into the stage-model rates
for that cell, all cells at once. Swapped into the tortoise closure it gives
the same rates to rounding error and the same simulated counts, at the same
speed. The swap is optional for now. It becomes useful when MPM's stochastic
projection exists, because the projection will read the rate table directly.

## What was tested

One line of `GenerateMatrixSampler()` was changed, in a copy:

```r
# before
if(rates) return(do_aas_exact_vec(js=thisPHI_J,as=thisPHI_A,f=thisYR_REC,t=thisMA))

# after
if(rates) return(aas_cols(MPM::rates_aas(data.frame(
  fys = thisPHI_H, js1 = thisPHI_J, as = thisPHI_A,
  f = thisPR*thisCS*thisNS*thisHS*thisPF, dur1 = thisMA))))
```

with a five-line adapter that reads the tortoise model's columns out of the
rate table:

```r
aas_cols <- function(rt) data.frame(
  stay   = rt$surv[,1]*rt$prob[,1,1],   # juvenile survives and stays
  mature = rt$surv[,1]*rt$prob[,1,2],   # juvenile survives and matures
  fec    = rt$fec[,2]*rt$fys[,1],       # recruits per adult female
  adsurv = rt$surv[,2],
  lambda = rt$lambda_ref)
```

The original and the changed closure were then run on the same inputs:
parameter draws from `sample_params()` with the run's own seeds (15 replicates
in each of two scenarios, with and without the recruitment boost; `params.RData`
of the run `12_17_26_long_d2_dd3`), and 20,000 cells per replicate with made-up
climate values spanning the range the model sees (baseline temperature 16 to
25, warming 0 to 5, June and April-May differences 0 to 6).

| Check | Result |
|---|---|
| Largest difference in any of the five columns, 30 replicates x 20,000 cells | 2.2e-16 |
| `do.stoch.proj()` with the same seed, ceiling 15 | identical counts in all 600,000 cells |
| Growth rates covered | 0.96 to 1.17 |
| `lambda_from_rates()` against the `lambda` column, 327,017 cells | 2.2e-16 |
| Single-matrix path (`MPM::do_aas()`) against `rate_matrix()` of the table | identical |
| Time for 327,017 cells, whole closure call | 3.1 s before, 2.8 s after |

## Two things to know

- **Recruitment is passed in two parts.** The tortoise code hands over one
  number, recruits per adult female, with first-year survival set to 1. The
  call above passes fecundity (`thisPR*thisCS*thisNS*thisHS*thisPF`) and
  hatchling survival (`thisPHI_H`) separately. The growth rate and the share
  of juveniles maturing depend only on their product, so the rates are the
  same. Keeping them apart lets a later projection draw eggs and hatchling
  survival as separate steps, and report each.
- **The share maturing uses the year's own rates**, as the tortoise code does
  now. `rates_aas()` can instead take it from expected rates (argument `ref`),
  so that a poor year lowers survival and fecundity without changing the age
  mix inside the juvenile class. That changes results and is a modelling
  decision for the tortoise project, not part of this swap.

## A question for the tortoise project

The simulation passes age at maturity as the juvenile duration (`t = thisMA`).
In MPM the census is just before breeding, juveniles occupy ages 1 to `dur`,
and first reproduction is at age `dur + 1`. The demography paper's code uses
`dur = ma - 1` for that reason. If `thisMA` means age at first reproduction,
the simulation's juvenile period is one year longer than intended; if it means
years spent as a juvenile, nothing is wrong. Worth confirming which is meant.
The swap above keeps the current behaviour either way.

## What is not covered yet

- The yearly draw (`do.stoch.proj()`), including the ceiling on maturation.
  MPM's projection is the next piece of work and will be tested against
  `do.stoch.proj()` on the same yearly rates. Recruits will be drawn in steps
  rather than as one Poisson draw, so that comparison is of distributions, not
  of matching draws.
- Dispersal, burning and the climate inputs stay in the tortoise code.

## To repeat the test

The script is `dev/tortoise_swap_test.R`. It reads the tortoise folder and
writes nothing to it. It needs `mvtnorm` and `popbio`, and the paths at the top
set to the tortoise code and to a run folder holding `params.RData`.

## Smoke test inside the simulation (2026-12-24)

`dev/tortoise_smoke_test.R` runs `doReplicate()` as it is and again with
`rates_aas()` building the rates and `project_step()` making the yearly draw,
on the real rasters, dispersal and per-cell ceilings. It reads the tortoise
folder and writes only to the folder given as its first argument. The two
functions are swapped by name (`do_aas_exact_vec`, `do.stoch.proj`); the
replicate function is unchanged apart from an offset on the seed for chance
events, so that many runs share one parameter draw.

Each comparison: 25 runs per version for each of two parameter draws,
dispersal type 2, saved parameters from the smoke run folders.

| Run | Years | Largest gap between means, in standard errors |
|---|---|---|
| density type 3, no climate change | 15 | 1.7 |
| density type 3, with climate change | 3 | 1.4 |
| density type 1, no climate change | 15 | 4.1 (adults, one parameter draw); 0 with fresh seeds, see below |

- **Juveniles, adults, occupied cells and animals lost for want of room agree
  year by year** in the first two runs, and the spread across runs is alike.
  Year 15, first draw: 164,811 against 164,569 juveniles, 45,576 against
  45,508 adults, 7,736 against 7,736 occupied cells.
- **The one gap was chance.** Under density type 1, adults for one parameter
  draw were 107 lower with MPM at year 15 (of 32,700; 4 standard errors).
  On the real starting state the rates were identical and one year of the
  draw gave the same means over 400 repeats. Repeated with 60 fresh seeds per
  version, the gap was +23 (1.4 standard errors) and no year exceeded 1.8.
- **Run time is the same**: 28 s against 28 s in the projection step over 15
  years.

What this test did not cover:

- **The ceiling never held an animal back.** MPM's tally of blocked
  maturations was 0 in every run, under both density types: adults start
  below the ceiling in every occupied cell and decline or grow slowly over
  15 years. The ceiling rule is tested against `do.stoch.proj()` only
  outside the simulation (the package tests).
- **Climate change for 3 years only**, because this machine holds three
  years of the yearly climate layers, and three years of the urbanization
  burn multipliers (the script builds the rest of those in its output
  folder).
- **One scenario per run and two parameter draws**; no test of extinction
  risk or of the long runs.
