# Plan: extending MPM towards population-based PVA

Written 2026-12-17 from a planning thread in the OpenPVA staging folder
(`E:\Dropbox\My collaborations\Resit\OpenPVA`). This is a handoff for the session
that will do the work here. Nothing in this plan has been implemented in MPM yet.

Read `CLAUDE.md` in this repo first. Its rules on regression safety and the
tortoise paper take precedence over anything below.

## Goal

Grow MPM from "build a matrix from life history" into the core of a scalable,
population-based (count-based) PVA toolkit: stochastic projection, then a lattice
population standard, then generic dispersal. Each feature is released with a
handoff document so the gopher tortoise range-wide PVA can adopt it. The result
may later be integrated with Barry Brook's OpenPVA, if he agrees.

Kevin's reasoning: individual-based models are the right tool for testing
assumptions and deriving emergent relationships (density dependence, dispersal
kernels). Population-based models are the right tool for huge landscapes,
millions of animals, and thousands of range-wide sensitivity runs.

## Context

### OpenPVA

- Barry Brook's R package, `github.com/BWBrook/OpenPVA`, v2.4.1. Local clone:
  `E:\GIT\OpenPVA`. Installed in R 4.5.1's user library.
- An execution engine for individual-based PVA: an ordered list of process
  objects, each declaring the state it reads and writes; the engine owns time,
  replicate random-number streams, accounting, provenance and ensembles.
- Base R only, no compiled code, no dependencies beyond recommended packages.
- Individual-based only. Its scope document (`docs/vision_and_scope.md`) says an
  aggregate population representation "is not required for the first
  realignment": deferred, not rejected.
- Spatial support is discrete patches only (a `patch_id` field and a dispersal
  process). No coordinates, distances or kernels.

### What was tested on 2026-12-17

Scripts are in `E:\Dropbox\My collaborations\Resit\OpenPVA\tests\`.

| Script | Result |
|---|---|
| `crosscheck_mpm_lifetable.R` | `mpm()` (unroll) and `OpenPVA::life_table_metrics()` agree on lambda, R0 and generation time to 3e-13 for three life histories. |
| `benchmark_scale.R` | OpenPVA's individual-based engine: about 0.07 s per simulated year per 100,000 individuals, linear to 1 million (no space, no pedigree). |
| `aas_vs_unroll_transients.R` | Deterministic, single population, 81 years. AAS and unroll are identical from a stable start. From an adults-only start AAS has 22–25% more adults at year 81 (peak 1.32–1.41 x). A five-fold pulse of one-year-olds: 2–3%. |
| `prototype_counts_in_globals.R` | A cells x stages count matrix kept in OpenPVA's `globals`, with three custom processes, ran on the unmodified engine: 200 x 200 lattice, 48,000 to 3.2 million adults over 81 years, 1.4 s per replicate. Seeds, declared-write checking and `summarise_pva()` worked. The birth/death accounting ledger, built-in demographic processes and the formula authoring layer do not apply to counts. Toy model: constant rates, nearest-neighbour dispersal, no raster input. |

### The gopher tortoise model

- Code: `E:\Dropbox\GopherTortoise\Analysis\PVA\Rcode`. Read its `CLAUDE.md` and
  `UPDATES.md` before proposing changes to it. Main file:
  `001_00_simulation_functions_v3.R`.
- Female-only, two stages (juvenile, adult), integer counts per 1 km cell,
  annual steps 2019–2100, 327,017-cell domain, about 4,000 occupied cells and
  46,653 adult females at the start. Requires MPM >= 0.3.0.
- The functions this plan would generalise:
  - `do_aas_exact_vec(js, as, f, t)`: AAS rates for all cells at once (columns
    `stay`, `mature`, `fec`, `adsurv`, `lambda`). Tested there against
    `MPM::do_aas()` cell by cell.
  - `do.stoch.proj(juv, ad, rates, ceil)`: binomial adult survival, one fate per
    juvenile (stay, mature or die), Poisson recruits, maturation capped by room
    under a per-cell adult ceiling.
  - `make_dist_fn()`, `make_dispersal_kernel()`, `build_dispersal_kernel()`:
    kernels parameterised by mean distance, with a polar-integrated centre cell.
  - `do_dispersal_focal()`: sparse moving window over occupied cells, habitat
    weighting, road mortality, capacity-limited settlement, return to source.
- Only adults disperse. Density dependence blocks maturation when a cell is at
  its adult ceiling (three `DD_TYPE` variants).

### A limitation this work could address

AAS assumes a stable age mix within the juvenile stage. Newly colonised cells
start with adults only, so AAS lets their offspring begin maturing the next year
instead of after the full juvenile period. The size of the effect in the
range-wide model has not been measured. Two checks were proposed and not run:

1. From existing tortoise runs, the share of final adults in cells that were
   empty in 2019 (the per-cell summaries already separate starting and new cells).
2. A small stochastic cluster test with the real dispersal and ceiling functions.

A stochastic layer that accepts both AAS and unrolled models would let the
tortoise model test this by configuration.

## Step 1: stochastic projection

Design points agreed in discussion:

- **Keep survival/transition and fertility separate.** A projection matrix alone
  cannot be simulated with integer animals: transitions are binomial or
  multinomial, births are Poisson. `mpm` objects (or the rate tables built from
  them) must carry both parts.
- **Vectorise over populations.** One row of vital rates per population or cell
  in; transition rates for all of them out; one call projects them all. This is
  the tortoise model's pattern and the reason it scales.
- **Structure-agnostic.** The same projection function accepts AAS and unrolled
  models. A vectorised unroll builder is needed alongside the AAS one.
- **Each animal gets one fate per step**, so counts are conserved exactly when
  nothing dies or is born (the tortoise code fixed a double-counting bug of this
  kind on 2026-11-17).
- **Environmental variation and parameter uncertainty** are draws on the
  vital-rate scale (logit-normal survival, log-normal fecundity, correlation
  among rates, temporal autocorrelation), per year or per replicate, feeding the
  vectorised builders.
- **Outputs:** stochastic growth rate, quasi-extinction risk.

Open: whether the first release covers environmental variation or demographic
stochasticity alone. Kevin has not decided.

Tests to plan for:

- the mean of many projections matches the deterministic matrix;
- variances match binomial and Poisson theory for simple cases;
- exact conservation with no births or deaths;
- equivalence with the tortoise model's `do.stoch.proj()` and
  `do_aas_exact_vec()` on the same inputs;
- an independent check against an OpenPVA individual-based model with the same
  rates (mean and variance of trajectories).

## Step 2: lattice standard and dispersal

- **State as plain R:** an integer matrix of cells x classes, a small grid
  description (rows, columns, resolution), covariates as per-cell vectors.
  Rasters stay at the edges; `terra` in Suggests only.
- **Kernel construction** ported from the tortoise code.
- **Kernel application** as a separate layer: the sparse occupied-cell window
  with capacity, and pooled multi-class dispersal.

Ideas discussed for structures with several dispersing classes (untested):

- **Pool, then label.** Draw leavers per class, pool them, do the window read
  and the multinomial over destinations once per source cell, then assign
  classes to movers with hypergeometric draws from the leaver mix. Exact when
  the classes share a kernel; class-specific leaving probabilities are fine.
- **Ceilings with a fixed-size unrolled matrix.** Kevin's position: keep the
  matrix size constant across cells and time (several adult age classes, up to
  the age when all are mature), as `do_unroll()` does, because it handles
  variable age at maturity and ramps on survival and fecundity. That decision
  is not up for revisiting without compelling reasons. Maturity is then a
  share of each age class, so there is no maturation event to block. One
  option: treat the ceiling as a cap on breeding females by scaling the mature
  shares down where expected adults would exceed it. This changes the rule
  that an adult stays an adult, so collaborators should see it before it is
  adopted.

## Conventions, so a later merge with OpenPVA is mostly mechanical

- Base R only in Imports; no compiled code.
- Functions take state and return state. They never call `set.seed()` and keep
  no hidden state.
- Every feature should be runnable as an OpenPVA process through a thin wrapper
  (`pva_process()` reading and writing `globals`), as in
  `prototype_counts_in_globals.R`.

## Constraints from this repository

- **Existing functions and their numerical results are frozen.** The tortoise
  paper (revision due 4 February 2027) cites commit `cb317d1` and installs from
  GitHub. Add new functionality alongside; never rewrite history on `main`.
- **No rename for now.** A name such as "MPM-PVA" was discussed. Decision
  deferred until the paper is out and until Barry has been consulted about
  integration.
- **One package for now.** Growing MPM is simpler for one developer and the
  vectorised builders belong here. Splitting simulation into a second package
  later remains possible.

## Handoff documents for the tortoise PVA

One per feature, following the existing pattern (`dev/UPDATING_tortoise_paper.md`
here; `mpm_do_aas_exact_handoff.md` in the tortoise project). Each should give:

- what it replaces in the tortoise code;
- an equivalence test against the current tortoise function on the same inputs;
- the migration steps;
- which release tag to pin (the tortoise code's `loadPackages()` checks the
  MPM version and installs a tag).

Step 1 is the natural first handoff: it replaces code the collaborator already
maintains.

## Status with Barry

As of 2026-12-17 Barry has not been told about this plan. Kevin intends to write
to him with it. Barry approves anything that goes into OpenPVA; no fork of his
repository exists yet.

## Update, 2026-12-18: status and tentative design decisions

Added after a planning session in this repository. Everything in this section
is **tentative**: agreed in discussion with Kevin, open to revision before code
is written. Nothing here is implemented.

### Status changes since 2026-12-17

- Kevin wrote to Barry, Resit and Bob on 2026-12-17 with the plan, so the
  "Status with Barry" section above is out of date. Barry has not yet answered
  whether a population-based option belongs inside OpenPVA or in a companion
  package.
- Resit replied on 2026-12-18: separate the transition and reproduction
  matrices, and meet online in January or February 2027. Discussion points for
  that meeting are in
  `E:\Dropbox\My collaborations\Resit\OpenPVA\MEETING_DISCUSSION_POINTS.md`.
- The tortoise model has no year-to-year environmental variation in vital
  rates, has made dispersal type 2 its primary model, and added density
  dependence type 3 (see its `UPDATES.md`).

### Order of work

1. Vectorised rate builders (the structural change; details below).
2. Stochastic projection with demographic stochasticity only. Decided
   2026-12-18; this settles the question left open under "Step 1" above.
3. Kernel construction (may ship alongside 2).
4. Lattice standard and dispersal application, once the tortoise dispersal and
   density-dependence choices settle.
5. OpenPVA adapter, kept as a script or vignette until Barry answers.

The first commit of any of this sets the version to `0.3.0.9000` and opens a
development heading in `NEWS.md`.

### The rate table

A plain list describing `n` rate sets over `C` classes. Survival/transition and
reproduction are kept separate, and primitives are stored, not only products.

| Element | Shape | Meaning |
|---|---|---|
| `surv` | n x C | survival of each class |
| `advance` | n x C | fraction of survivors that move up one class |
| `frac_repro` | n x C | share of the class that breeds |
| `fec` | n x C | fecundity of a breeder, before first-year survival |
| `fys` | n | first-year survival |
| `lambda_ref` | n | AAS only: the growth rate the advance fractions assume |

- The matrix of a row: diagonal `surv (1 - advance)`, subdiagonal
  `surv * advance`, first row `frac_repro * fec * fys`.
- This "chain" form (stay, or move up one class) covers every matrix MPM builds
  now. Names `advance` and `frac_repro` replace the earlier `move` and `mature`
  (Kevin, 2026-12-18; `move` would clash with dispersal).
- The lambda of a row's actual matrix always comes from a vectorised lambda
  function, never from `lambda_ref`.
- **Under discussion:** whether to generalise the chain from the start so that
  true stage matrices (size classes, skipping) fit the same object. See
  "Stage matrices" below.

Other points:

- **Rows are rate sets.** A row can be any population, year or replicate. The
  projection takes an index mapping populations to rows, so cells with the same
  rates share a row.
- **Fixed size for unrolled models.** All rows get the largest number of
  classes any row needs; shorter juvenile periods are padded with adult age
  classes. Lambda and R0 are unchanged by padding.
- **Input:** one data frame, one row per rate set, fixed column names `fys`,
  `js1`, `js2`, ..., `as`, `f`, `dur1`, `dur2`, ...; optional `js1_min`,
  `dur1_min`, `dur1_max`, `dur1_sd`, `old_age`, `max_age`. These names are what
  correlation matrices and loadings will refer to.
- **Helpers:** a constructor with the `gen_scen()` argument names, a converter
  from a `gen_scen()` list or `mpm` object, and a checker that reports problems
  by row and column.
- **Fecundity by age:** a table of relative fecundity by age shared by all
  rows, multiplied by each row's `f`. Per-row tables can come later without
  changing the object. AAS keeps refusing a fecundity table.
- **AAS advance fraction from expected rates.** The builder takes expected
  (noise-free) rates, which set the advance fraction and `lambda_ref`, and
  realised rates, which set survival and fecundity. With no noise the two are
  the same and the current tortoise calculation is reproduced. Where expected
  rates trend, the fraction follows the trend.
- **`do_fas()`** gets no vectorised form and no further development.
- **`do_unroll()` refactor (not yet answered by Kevin):** move the
  survival-by-age and stage-share code into an internal function used by both
  `do_unroll()` and the vectorised builder, with the fixtures confirming
  identical output.

Tests planned: each row's matrix equals `do_aas()` or `do_unroll()` to 1e-12
over the existing fixtures (the tortoise grid built in one call); the AAS
builder matches the tortoise model's `do_aas_exact_vec()` row by row; padded
rows keep lambda and R0; a speed benchmark on 327,000 rows.

### Environmental stochasticity (design only; not in the first releases)

- Variation acts on vital rates that go into the builders, never on matrix
  entries.
- Deviates are a plain array of standard normals indexed by year, population
  and rate. Correlation among rates: a correlation matrix or loadings on one
  "good year" factor. Over time: AR(1). Over space: a matrix for a few
  populations; a regional factor or kernel-smoothed noise for a lattice.
- **Quantile mapping on the natural scale** (Kevin agreed 2026-12-18): the user
  gives a mean and standard deviation; `u = pnorm(z)`; survival from a beta,
  fecundity from a log-normal or gamma.
- The correlation entered is that of the normal scores. Estimating from data
  uses the rank correlation, converted by `rho = 2 sin(pi rho_S / 6)`.
  Hand-entered values are documented as such and not adjusted.
- **Input from yearly matrices:** users give matrices already split into
  survival/transition and fertility; vital rates are backed out and summarised,
  with sampling variance subtracted where it is known. Resampling whole
  observed years was rejected (Kevin, 2026-12-18): too few years in most
  studies.
- Parameter uncertainty uses the same mechanism, one draw per replicate.

### Stage matrices (raised 2026-12-18, under discussion)

The Lahontan cutthroat trout PVA (`G:\My Drive\LCT PVA`, code in
`LCT_Rcode\00_LCT_Functions.R`) is a second case study: four size classes per
sex, growth that can skip a class, fecundity by size, recruits split between
female and male classes, a few named populations (lake and stream reaches) with
class-specific movement, and rates driven by covariates and posterior draws.

Agreed by Kevin on 2026-12-18 (tentative, like the rest of this section): the
rate table accommodates true stage matrices from the start. This supersedes
the `advance` element in the table above.

- Replace the single `advance` fraction with destination probabilities over a
  small set of class offsets (for example stay, +1, +2), stored as
  rows x classes x offsets, summing to 1 for each class. The chain is the case
  with offsets stay and +1, so nothing is lost and no second object type is
  needed.
- Add a newborn allocation: the share of recruits entering each class.
- Test data taken from the trout model must be synthetic: the Summit Lake
  Paiute Tribe's estimates and posterior draws do not go into this repository.

Proposed, not yet agreed:

- A general constructor from survival, conditional transition probabilities
  and fecundity by class. It is the same decomposition needed for yearly
  matrices above.
- Life-history outputs for general stage models from the separated parts
  (R0, life expectancy and generation time from the fundamental matrix).

### Census timing (raised 2026-12-18, under discussion)

Kevin's inclination: the pre-breeding census stays the core format; helper
functions convert post-breeding (and perhaps mid-year) models to it.

### Structure audit, 2026-12-18 (proposed; awaiting Kevin)

An audit of the rate table against every current and planned feature led to
three proposed refinements. None is agreed yet.

1. **Explicit destinations instead of offsets.** Store an integer matrix `to`
   (classes x D, shared by all rows) naming up to D destination classes for
   each class, and `prob` (rows x classes x D). Offsets are the special case
   `to = class + offset`. This also covers a jump from any juvenile age to a
   single adult class, sex blocks, and breeder/non-breeder states, with D
   staying at 2 or 3.
2. **Newborn classes.** `born_into` (K class indices) and `born_share`
   (rows x K), with first-year survival allowed per newborn class. Reserved,
   not built: shares that depend on the parent's class.
3. **Class labels.** Per-class attributes (age, stage, sex) so that outputs,
   dispersal eligibility and ceilings can refer to groups of classes.

A finding about `do_unroll()` with variable durations. It pools juveniles and
adults of the same age, taking the adult share of each age from the duration
distribution alone. A model that tracks juveniles and adults separately
(each juvenile matures with the hazard implied by the duration distribution)
gives the same lambda when juvenile and adult survival are equal, and a
slightly different one otherwise:

| js | as | dur (min, max) | `do_unroll()` | tracked |
|---|---|---|---|---|
| 0.75 | 0.95 | 9 (6, 13) | 1.018846 | 1.020578 |
| 0.85 | 0.85 | 9 (6, 13) | 1.033748 | 1.033748 |
| 0.50 | 0.95 | 9 (6, 13) | 0.953634 | 0.954524 |
| 0.75 | 0.97 | 17 (12, 22) | 0.971413 | 0.971550 |
| 0.95 | 0.60 | 9 (6, 13) | 1.123973 | 1.120993 |

Script: scratch only, not kept. `do_unroll()` is frozen and is not to be
changed; whether this is an approximation or the intended definition is
Kevin's call. A tracked-maturity builder would be an addition. It fits the
rate table with refinement 1 and would also give a real maturation event (for
ceilings), adult-only dispersal, fecundity by years since maturity, and no
"un-maturing" when age at maturity changes over time.

### Decisions and OpenPVA translation audit, 2026-12-18 (later the same day)

- **Agreed by Kevin:** explicit destination classes (`to`, `prob`) in place of
  offsets. D is the largest number of destinations any class has; there is no
  cap on it (D = C is a full matrix).

Audit against OpenPVA 2.4.1 (`R/processes_demography.R`, `R/life_table.R`).
Proposed, awaiting Kevin:

- **Rate table to individuals: always possible.** Each individual carries a
  class index (and a patch). Survival is `surv[class]`, a transition process
  draws the destination from `prob`, and reproduction maps one to one:
  `frac_repro` is OpenPVA's `breeding_probability`, `fec` its `litter_size`
  mean, `born_share` its `offspring_sex`, and `fys` the survival of age-0
  animals. A translator can generate the process list from a rate table.
- **Individuals to rate table: only for class-structured models**, those
  whose rates depend on class fields, environment globals and abundance.
  Pedigree, inbreeding, mate availability, kinship limits, markers and
  continuous individual traits have no count equivalent. For the
  class-structured subset the table can be read off by evaluating the
  model's rate functions on one synthetic individual per class.
- **Recruits in three draws**, to equal OpenPVA in distribution: breeders
  binomial on `frac_repro`, births Poisson on breeders x `fec`, first-year
  survivors binomial on `fys`. A single lumped Poisson is not the same
  distribution when `frac_repro` < 1. With `frac_repro = 1` and `fys = 1`
  (the tortoise model) it reduces to the single Poisson draw.
- **The projection returns event tallies** (breeders, births, deaths by
  class) as well as the new state, so OpenPVA's events and census can be
  filled in.
- **Comparisons are statistical.** OpenPVA draws one uniform per individual;
  counts use binomials. Means and variances agree; random streams do not.
- **Pooled maturity does not translate.** As individuals, a pooled age class
  means each animal breeds with probability equal to the adult share of its
  age, independently each year. The tracked form (a persistent mature state
  and a maturation hazard) is the natural individual-based model.
- Not matched: OpenPVA's `ceiling_process` removes individuals above
  capacity, a different rule from a maturation cap; OpenPVA has a variable
  time step (`dt`), MPM is annual; OpenPVA has no kernel dispersal.

Maturity (agreed by Kevin, 2026-12-18): keep both forms as builders into the
same rate table. Pooled stays the definition of `do_unroll()`. Tracked is an
added builder, recommended for stochastic and spatial projection when
durations vary. The two are identical when every duration is a fixed whole
number. Rule of thumb: a schedule by age (survival ramp, senescence,
fecundity by age) can be pooled; a state in which animals of the same age
differ and which affects rates or processes needs its own classes.

### Agreed by Kevin, 2026-12-18 (end of session)

These were listed above as proposed or awaiting Kevin; all three are now
agreed (tentative, like the rest of this update).

- Newborn classes and shares (`born_into`, `born_share`, first-year survival
  per newborn class) and class labels (age, stage, sex).
- Recruits drawn in three steps (breeders, births, first-year survivors), and
  a projection that returns event tallies with the new state.
- Refactor `do_unroll()` internally so the vectorised builder shares its
  code. `do_unroll()` becomes a thin wrapper; every fixture must still match
  at its current tolerance, and any difference is reported before going on.

Still open: function names (to be proposed with the rate-table object), and
whether the tracked-maturity builder ships in the first release or the second.

### Rate-table object built, 2026-12-18

`R/rate_table.R` and `tests/testthat/test-rate_table.R`. Kevin approved the
names `rate_table()`, `rate_matrix()` and `rates_from_matrix()`; all three are
exported. `check_rate_table()` is internal.

Kevin's position (2026-12-18): MPM is opinionated about keeping reproduction
apart from survival and transitions, because PVA needs them separate even
though most published matrices add them together. Consequences so far:
`rates_from_matrix()` requires `U` and `F` separately and refuses a single
combined matrix with a message saying why; it takes optional `frac_repro` and
`fys` to split fertility further; the help pages steer users to building from
vital rates. Later builders and helpers should follow the same line.

Next: the vectorised AAS builder.

### Input from the trout project, 2026-12-18

The trout thread wrote a note for this one (now at
`dev/NOTES_ARCHIVE/LCT_NOTE_2026-12-18.md`, untracked). That project rebuilt
its simulator the same day around a rate table in this layout, with a local
`project_rates()` (one multinomial per class, stepwise recruits, event tally)
that can serve as a reference for equivalence tests on made-up inputs. Its
`to` matrix fills unused slots with a repeated class at probability 0; MPM
uses `NA` and refuses a repeated destination, so its handoff must say so.

Already covered here: the general constructor (`rate_table()`, built); a
validator run by default (built; a newborn share that does not sum to 1 is an
error, so "not recruited" must go into `fys` or `fec`); `frac_repro` apart
from `fec` with breeders in the tally (agreed); class labels (agreed); rates
built by the user's own function from each year's covariates (the design);
one posterior draw per replicate for all parameters (the design).

Adopted into the plan:

- **Lambda, R0, generation time and stable structure for any rate table**
  move up: the trout model needs them and still calls `popbio::lambda()`.
- **Tests for the projection:** exact conservation when nothing dies or is
  born; survivor variance equal to the binomial variance; mean of many
  projections equal to matrix times abundance; a seeded reference run; the
  made-up trout table as a fixture beside the tortoise ones.
- **Empirical marginals in quantile mapping.** The trout model resamples the
  fitted year effects of one rate. Mapping `pnorm(z)` to a quantile of a set
  of estimated values does this inside the agreed design and keeps the
  correlation among rates. It is different from resampling whole years.
- **A worked example of covariate-driven rates** (covariates drawn each year,
  rate sets built from them), in place of a new feature.
- **Later process functions:** removal of a fixed number of animals without
  replacement (multivariate hypergeometric); ceilings on a labelled group of
  classes and on recruits; a population lost in a catastrophic year (a rate
  set with survival 0, tied to the same covariate draw).

For discussion with Kevin (not decided):

1. **Release order.** The trout project could adopt a tagged release if one
   exists in time for its own schedule. It needs the general constructor
   (done), general lambda and the stochastic projection.
   The tortoise model needs the AAS builder and the projection. Neither needs
   the vectorised unrolled builder or the tracked-maturity builder first.
   Suggested order: AAS builder, general life-history outputs, stochastic
   projection, release; unrolled and tracked builders after.
   **Kevin, 2026-12-18: do not plan around the trout schedule for now. Keep the
   original order of work and revisit in January or February 2027.**
2. **Movement among a few named populations**, as a step of its own and
   before lattice kernels: a probability by class and origin-destination
   pair, one multinomial per class and origin. Related: recruits of one
   population allocated to others at birth, which means the three recruit
   draws must be usable as separate steps (births, allocation, first-year
   survival of the destination).
3. **Survival that depends on whether the animal bred.** An optional second
   survival column for breeders, used after the breeder draw; the matrix uses
   the weighted average. The alternative is breeder and non-breeder classes.
4. **`prob_from_logits()`**: a helper that turns a baseline and effects into
   destination probabilities with an explicit reference option, so effects
   cannot cancel in the softmax, an easy mistake to make by hand.
5. **First-year survival as named steps** (egg to hatch, hatch to age 1), for
   reporting and sensitivity; the matrix needs only the product.
6. **A mask of active classes per population**, in place of survival 0 in
   unused classes.

### Status at the end of 2026-12-18

Built on branch `pva-extension` (not pushed): the rate table (`rate_table()`,
`rate_matrix()`, `rates_from_matrix()`) and the vectorised AAS builder
`rates_aas()` (name approved by Kevin; each row equals `do_aas()` to 1e-12,
matches the tortoise model's `do_aas_exact_vec()` to 1e-10, and takes 1.5 s
for 327,017 rows against 1.2 s for that function).

Next: the internal refactor of `do_unroll()` and the vectorised unrolled
builder. Not started.

### Continuous functions and integral projection models (Kevin, 2026-12-19)

Notes for the next session. Nothing here is designed or built.

**What Kevin wants.** The data structures now being fixed should accommodate
integral projection models. More generally, users should be able to supply
vital rates as continuous functions (survival, growth, reproduction as a
function of age or size) and have MPM discretise them into matrices in a
sensible way. Kevin's view: this is simpler and safer than asking for the
full discretisation, which often produces mistakes. Statistical tools will
increasingly give vital rates as functions of environment, individual traits
and density, and MPM should take those as inputs. There should also be tools
to test sensitivity to the discretisation scheme, for example the number and
placement of size classes.

**First check against the rate table (Claude; to be confirmed with Kevin).**

- The split already matches an IPM kernel, `K = P + F` with
  `P(z', z) = s(z) G(z', z)` and
  `F(z', z) = p_b(z) b(z) c_0(z') * establishment`:
  `surv = s`, `to` and `prob` = `G` integrated over bins, `frac_repro = p_b`,
  `fec = b`, `born_into` and `born_share` = offspring size distribution,
  `fys` = establishment. No change to the object is needed to hold one.
- `classes` can carry `lower`, `upper` and `mid` columns for size bins.
- **Limit 1, storage.** A growth kernel is dense: every class reaches every
  class, so `prob` is `n x C x C`. With 100 to 200 bins that is fine for a
  few rate sets and too large for many populations and years. Options: build
  rate sets on demand from the functions, or a coarser table for projection
  (see collapse below).
- **Limit 2, offspring size.** `born_share` does not depend on the parent's
  class. An IPM where offspring size depends on parent size does not fit
  without an added dimension.
- **Discretisation rule.** Integrate the growth distribution over each bin
  (differences of the cumulative distribution), not the density at the
  midpoint: probabilities then sum to 1 by construction. Eviction (mass
  outside the size range) must be handled by a stated rule; `check_rate_table()`
  already refuses a `prob` that does not sum to 1.
- **Age.** `do_unroll()` is already a discretisation of functions of age:
  ramps, the fecundity table, and variable durations (a maturity curve). The
  unrolled builder could take `surv(age)`, `mature(age)` and `fec(age)`
  directly, with the present inputs as special cases. Worth deciding before
  the `do_unroll()` refactor, since the shared internal function would be the
  place for it.
- **Covariates and density.** Functions of the form `rate(z, covariates)`
  evaluated once per rate set fit the agreed design (rows are rate sets,
  variation acts on vital rates). Density dependence needs evaluation each
  year in the projection, so the projection should accept a function that
  returns a rate set, not only a fixed table.
- **Collapse to few classes.** A stage matrix with a few wide size classes
  assumes animals are spread evenly within each class: the same error as
  `do_fas()`. The sound route is the one AAS takes for age: compute on a fine
  mesh, then collapse to the user's classes with the stable within-class
  distribution. This would give small tables for projection that keep lambda.
- **Sensitivity to discretisation.** One function that takes the continuous
  specification and a set of schemes (number of bins, break points, rule) and
  returns lambda and other outputs for each. It needs the general lambda for
  rate tables, already moved up the list.

For discussion with Kevin: whether continuous inputs change the order of
work (decide before the `do_unroll()` refactor); on-demand rate sets against
stored tables; whether parent-dependent offspring size is in scope; the
eviction rule; function names.

### Proposal: a rates-by-age core under `do_unroll()` (2026-12-22)

From a handoff note written in the OpenPVA staging thread after a discussion
with Kevin (now at `dev/NOTES_ARCHIVE/HANDOFF_continuous_inputs.md`,
untracked). **A proposal: Kevin asked for it to be written up and has not
approved the details. Nothing is implemented.** It answers the question
above about the `do_unroll()` refactor.

**The observation.** `do_unroll()` already reduces its inputs to three
vectors over whole ages before it builds the matrix: survival by age
(`rowSums(S*P)`), share mature by age (`P[, adult]`) and fecundity by age.
Ramps, duration distributions, the fecundity table and senescence are ways
of producing those vectors. Functions of age are the general case.

**Three layers.**

1. *Internal core, rates by age* (name open; the note writes
   `unroll_core(surv, mature, fec, fys)`). Each of `surv`, `mature`, `fec`
   is a vector over whole ages, or a matrix with one row per rate set. It
   returns a rate table. It must also be told how the last class ends: a
   self-loop (no maximum age) or no survival out of it (maximum age). This
   is the refactor agreed on 2026-12-18, with its interface defined as rates
   by age and not as stages and durations.
2. *Existing functions as wrappers.* `do_unroll()` keeps its signature and
   output: its body turns the stage inputs into the three vectors, then
   calls the core. Every fixture must match at its current tolerance.
   `gen_scen()`, `mpm()`, `ramp_fun()`, `vari_dur()` and `do_aas()` are not
   changed. The vectorised unrolled builder computes the vectors for many
   rate sets and calls the same core.
3. *A front end for functions of age* (name open; the note writes
   `rates_from_age(surv, mature, fec, fys, max_age)`, each of the first
   three a `function(age)`). It evaluates the functions on the age grid and
   calls the core. Kept apart from `mpm()`, whose stage arguments do not map
   cleanly onto functions of age.

**Decisions the age version needs (Kevin's).**

- What "survival at age" means: annual survival at each whole age, or a
  mortality hazard integrated over each year. Proposed: accept both under
  different argument names, since confusing them is the kind of mistake the
  feature is meant to prevent.
- Maturity as a cumulative share by age (maps to `P[, adult]` and keeps the
  fixed-size layout).
- Where the ages stop: an explicit `max_age`, or a plus group once all three
  functions are flat to within a tolerance.
- Covariates: `function(age, x)` with `x` a data frame, one row per rate
  set, so one call builds a whole table.
- Density dependence: the projection accepts a function returning a rate
  set as well as a fixed table (already noted above).

**Size, as a second front end, later** (the note writes `rates_from_size()`;
name open): survival, growth, breeding share, fecundity and offspring size
as functions of size, plus the bin breaks, returning a rate table with a
dense `prob`. Proposed rules: growth supplied as a cumulative distribution;
mass outside the size range goes to the edge bins, with a warning above a
threshold; a collapse function from a fine mesh to a few classes using the
stable within-class distribution; a discretisation check across bin counts
and break placements. It needs a general lambda for rate tables and
`lower`, `upper`, `mid` columns in `classes`.

**Suggested order:** the core now (it is the planned refactor); the age
front end straight after; the size front end after the stochastic
projection, since neither case study needs it.

**Caveat for the help pages.** `do_unroll()` gets the mature share by
convolving stage durations, which is not exactly the share among survivors
when juvenile and adult survival differ (the pooled-maturity finding above).
That stays as it is. The help for the age front end should say that `mature`
is the share among animals alive at that age.

**Notes from the MPM thread (Claude, 2026-12-22).**

- The proposal agrees with the check of 2026-12-19 and with the order of
  work; it adds one step (the age front end) and does not move the others.
- The note says parent-dependent offspring size "was left out of scope".
  That is not decided: it is on the list for discussion above.
- Bit-identical output is plausible but must be shown, not assumed. The core
  returns a rate table and `do_unroll()` returns a matrix, so the wrapper
  goes through `rate_matrix()`; a hand-built chain already reproduces
  `do_unroll()` exactly in `test-rate_table.R`. The rule stands: any
  difference beyond the fixture tolerances is reported before going on.
- A plus group with a self-loop needs survival, mature share and fecundity
  all constant from that age on. `do_unroll()` meets this today because the
  last class is fully adult; the age front end must check it.
- A maturation ceiling and the tracked-maturity builder are not covered by a
  pooled rates-by-age core. They remain separate items.

**Kevin, 2026-12-22:** the four decisions for the age front end (meaning of
survival at age, maturity as a cumulative share, where ages stop,
covariates) are put off for further discussion. They do not hold up the
refactor; the core's interface is still awaiting his approval.

### Rates-by-age core built (2026-12-22)

Kevin approved the core's interface on 2026-12-22. Internal, not exported:

- `rates_age(surv, mature, fec, fys, loop = TRUE, check = TRUE)` in
  `R/rates_age.R`: vectors over whole ages, or matrices with one row per
  rate set, to a rate table with classes `age1`, `age2`, .... `loop = FALSE`
  means the last age is the maximum age.
- `unroll_ages(fys, js, as, f, t)` in `R/do_unroll.R`: the first half of the
  old `do_unroll()` body, returning the three vectors and `loop`.
- `do_unroll()` is now `init_input_check()`, `unroll_ages()`, `rates_age()`,
  `rate_matrix()`.

Checked: output is bit-identical (`identical()`) to the previous commit on
4,000 random scenarios (one to three stages, ramps, non-integer and variable
durations, duration tables, senescence, fecundity tables) and on the 2,160
matrices of the tortoise grid; all fixtures pass; the check is clean.
`do_unroll()` is slower by 0.04 to 0.1 ms a call (1.2 to 1.7 times), from
building the table and converting it back.

One detail kept from the old code: without a maximum age the last class
survives at adult survival exactly, whatever the computed mature share.

Next: the vectorised unrolled builder (a vectorised `unroll_ages()` feeding
`rates_age()`); its name needs Kevin's approval.

**Kevin, 2026-12-23:** the repository may mention the trout project and the
tribe, as long as it holds no data and no sensitive information about that
project.

### Pooled maturity is a model choice, not an approximation (Kevin, 2026-12-23)

Kevin wrote `do_unroll()` this way on purpose. "Adult" means sexually
mature. Maturity and survival are not necessarily linked in the individual:
reaching maturity need not move an animal to a set adult survival rate, and
the survival ramp need not follow the maturation ramp.

This corrects the wording used above since 2026-12-18 ("issue", "finding",
"not exactly the share among survivors"). Read as Kevin intends, survival in
`do_unroll()` depends on age alone. The share mature among animals alive at
an age is then exactly the share from the duration distribution, and the
pooled model is exact. The "tracked" model is a different model, in which
survival depends on the individual's reproductive state. The lambda
differences in the table of 2026-12-18 are differences between two
biological assumptions, not an error in either.

Consequences:

- No caveat is owed to the tortoise paper, and the check on its
  variable-maturity scenarios is dropped. At most the supplement could state
  the assumption: survival depends on age, not on maturity status.
- The second builder is for **survival that depends on reproductive state**
  (for example breeders surviving at a different rate, as estimated in the
  trout project). It should be described that way, not as a more faithful
  form of `do_unroll()`. It merges with item 3 of the trout list (a second
  survival column for breeders, or breeder and non-breeder classes).
- One limit of the stage inputs remains: `do_unroll()` builds survival by
  age as stage survivals weighted by the stage shares, so the survival curve
  moves from the juvenile to the adult rate at the pace of maturation. The
  rates-by-age core removes that tie: `surv` and `mature` are separate
  inputs, and the planned front end for functions of age lets a user set
  each curve independently.
- The handoff note's caveat for the help pages (that `mature` is the share
  among animals alive at that age) is unnecessary under this reading.
- For translation to individuals (OpenPVA): age at maturity is assigned
  independently of survival, and survival is drawn by age.

**Kevin, 2026-12-23:** agreed that the stage inputs of `do_unroll()` do not
give this full flexibility. The new front end should: survival, maturity and
fecundity as curves by age that the user sets independently of one another.
A requirement for the front end for functions of age.

**Kevin, 2026-12-23:** the builder for survival that depends on reproductive
state is written with the stochastic projection. He considers it an
important feature for population projections, and it may become a priority
for the trout model, so the projection should be designed with it in mind
from the start (breeders drawn first, then survival drawn separately for
breeders and non-breeders). The representation (a second survival column, or
breeder and non-breeder classes) is not decided.

**Kevin, 2026-12-23:** movement among a few named populations is built
before lattice kernels: a probability by class and origin-destination pair,
one multinomial per class and origin so animals are conserved. Built with or
just after the stochastic projection. The lattice later supplies the same
step with probabilities in a sparse form. The three recruit draws stay
usable as separate steps, so recruits can be allocated among populations
between births and first-year survival.

**Kevin, 2026-12-23:** a helper from logits to destination probabilities is
added to the input helpers (after the builders). Baseline logits by class
and destination, effects, and a named reference destination; effects go to
the non-reference destinations only, and an effect supplied for the
reference is an error; output in the shape of `prob`, for one rate set or
many. Multinomial-logit form only; a chain of conditional steps is added if
a case study needs it. The name (`prob_from_logits()` in the trout note)
still needs approval.

**Kevin, 2026-12-23:** first-year survival may be held as named steps. An
optional element of the rate table, one column per step (for example egg to
hatch, hatch to age 1); `fys` stays as it is and must equal the product of
the steps when they are given, which the checker enforces. Designed with the
projection, where allocation among populations, a ceiling on recruits or a
year effect can act on or between single steps. Existing functions need only
the product and do not change. The element's name is not decided.

**Kevin, 2026-12-23:** the mask of active classes is deferred; revisit when
the movement step and the projection's inputs are designed (the mask belongs
to populations, which the rate table does not hold). In its place the
projection and the movement step must check for survivors arriving in a
class whose survival is 0 in that rate set (growth into an unused class, or
movement into a population where the class does not occur), and warn or
stop.

### Vectorised unrolled builder built (2026-12-23)

`rates_unroll(x, fec_age = NULL)` in `R/rates_unroll.R`, exported (Kevin
approved the name on 2026-12-23). Input as for `rates_aas()`, plus optional
columns `js1_min`, ...; `dur1_min`, `dur1_max`, `dur1_sd`, ...; `old_age`,
`max_age`. It feeds `rates_age()`.

- Shares code with `do_unroll()`: `stage_shares()` and `ramp_ages()` were
  moved out of `unroll_ages()` (output of `do_unroll()` still bit-identical
  on the 4,000-scenario snapshot and the tortoise grid). Rows with the same
  duration columns share one set of stage shares.
- Each row equals `do_unroll()` to 1e-12: the tortoise grid (1,080 rows with
  no maximum age and 1,080 with maximum age 120, each in one call), two
  stages with non-integer durations, ramps, variable durations with and
  without `sd`, senescence with differing maximum ages, fecundity by age.
- One size for all rows. Without a maximum age shorter rows get extra adult
  age classes; with one, classes past a row's own maximum age are empty
  (survival 0, share mature 0).
- Rows asking for an unattainable spread of durations give one warning with
  a count and the first row.
- Speed: 327,017 rows with no maximum age in 1.6 s (a `do_unroll()` loop
  would take about 130 s); 50,000 rows with maximum age 120 in 0.9 s; 50,000
  distinct rows with a ramp and variable durations in 5.8 s (one optimiser
  call per distinct ramp).
- `check_rate_table()` now sums probabilities with `rowSums(dims = 2)`; the
  old `apply()` took 8 of 11 s on the large case.

Limits to raise with Kevin:

- A table cannot mix rows with and without a ramp, or with and without a
  maximum age: the optional columns apply to every row, as the matching
  arguments of `do_unroll()` do.
- Size: 327,017 rows by 24 classes is 245 MB, because `surv`, `frac_repro`,
  `fec` and `prob` are each stored in full. With maximum age 120 the same
  rows would need about 1.2 GB.
- Duration tables given directly (`dur`/`prob`) have no column form.

Next: vectorised lambda and R0 for rate tables (names need approval).

### Lambda and R0 for rate tables built (2026-12-23)

`lambda_rates(x, tol, maxit)` and `r0_rates(x)` in `R/lambda_rates.R`,
exported (Kevin approved the names on 2026-12-23). One value per rate set.

- **Chains.** A table is a chain when newborns enter class 1 and survivors
  of every class stay or move to the next class (internal `rate_chain()`).
  That covers `rates_unroll()` and `rates_aas()` tables. With `P_j` the
  probability of surviving and staying, `G_j` of surviving and moving on,
  and `F_g` the fertility of class g, lambda solves
  `sum_g F_g prod_{j<g} G_j / prod_{j<=g} (lambda - P_j) = 1` and R0 is the
  left side at lambda = 1. All rate sets are solved together
  (`lambda_chain()`, `r0_chain()`).
- **Solver.** Newton steps in `v = log(lambda - p)`, `p` the largest `P_j`
  up to the last class whose offspring count, started at or below the root
  and kept inside a bracket (bisection if a step leaves it). With no
  self-loops this is the iteration of `lambda_mpm()`. The shift by `p`
  matters when lambda sits just above adult survival, as in the tortoise
  model: 5 to 8 steps instead of 13.
- **Other tables** (classes skipped or returned to, several newborn
  classes) are solved one rate set at a time: lambda from `eigen()` of
  `rate_matrix()`, R0 as `m' (I - U)^(-1) w` with `F = w m'`, which needs no
  eigen-decomposition because the offspring of every class are shared among
  newborn classes in the same way.
- **Checks.** Equal to `lambda_mpm()` and `r0_mpm()` to 1e-12 on the
  tortoise grid with and without maximum age 120, and on 60 rows with
  ramps, variable durations, senescence and fecundity by age; equal to
  `lambda_ref` to 1e-12 on 300 three-stage AAS rows; equal to `eigen()` for
  AAS tables with a separate reference, a size-class table with skipping,
  and a table with two newborn classes; the reference table of `CLAUDE.md`.
- **Speed.** 327,017 unrolled rows (24 classes): lambda 7 s, R0 1.6 s. The
  same rows as AAS: 1 s. 50,000 rows with maximum age 120: lambda 5 s, R0
  1.2 s. Tables that are not chains: about 0.3 ms per rate set.
- **Not done.** Generation time, stable structure, reproductive value and
  life expectancy for rate tables (names would follow the pattern
  `gen_time_rates()` and so on; not yet approved). A faster path for
  non-chain tables.

### Next phase and the tortoise swap test (2026-12-24)

Order agreed with Kevin on 2026-12-24: tortoise first, then trout.

1. Tortoise test of the deterministic parts, input helpers, handoff note.
2. Stochastic projection, demographic chance only, taking a rate table or a
   function that returns one each year (the tortoise model computes rates for
   the occupied cells of the year only, through a closure built once per
   replicate; storing every cell for every year is not possible).
3. What the trout model needs on top: survival that depends on breeding,
   movement among named populations, first-year survival as named steps.

**Swap test done.** `rates_aas()` in place of the tortoise model's
`do_aas_exact_vec()`, one line changed in a copy of its closure: rates equal
to 2.2e-16 over 30 replicate parameter draws x 20,000 cells, simulated counts
from its `do.stoch.proj()` identical with the same seed, same speed (2.8 s
against 3.1 s for 327,017 cells). Details and the adapter in
`dev/HANDOFF_tortoise_pva.md`; script in `dev/tortoise_swap_test.R`.

**Found while reading the tortoise code.**

- Its yearly draw caps maturation at a ceiling on adult females (juveniles
  that would mature with no room stay juvenile). The first projection needs
  this for the tortoise test, so the maturation ceiling can no longer wait.
  For a stage model it is a cap on one transition; the open question about
  unrolled models stands.
- It draws recruits in one Poisson step from fecundity times first-year
  survival. MPM draws in steps, so the comparison with the tortoise simulator
  is of distributions.
- It passes age at maturity as the juvenile duration, where the demography
  paper uses age at maturity minus 1. Raised in the handoff note as a
  question for the tortoise project.

### Input helpers built (2026-12-24)

In `R/vital_rates.R`, all exported (Kevin approved the names on 2026-12-24).

- `vital_rates(fys, js, as, f, dur, ..., data = NULL)` builds the table the
  builders take. Each rate is numbers, a one-sided formula evaluated in
  `data`, or a function of `data`. Names that are not covariates are looked
  up where the formula was written, so a model made inside a function keeps
  that replicate's parameter draws. With formulas or functions and no `data`
  it returns a function of `data` (class `mpm_vital_model`): the standard
  form of "a function called each year" for the projection, and the same
  pattern as the tortoise model's closure. Several stages: a list or matrix
  for `js` and `dur`; a plain vector is one stage.
- Limits, on purpose: no model fitting, no built-in link functions, formulas
  or functions only (no bare expressions). Correlated good and bad years
  will be a separate tool that produces covariates or deviations. Functions
  of age or size are a different axis (classes, not rate sets); the age
  front end should accept covariate formulas in the same way later.
- `check_vital_rates(x)` runs the builders' own checks (`rate_input()` and
  the new internal `rate_options()`, moved out of `rates_unroll()`). Range
  errors now name the column as well as the row.
- `prob_from_logits(eta, ref)`: logits for the destinations other than the
  reference, whose logit is 0; `ref` has no default, so the reference is
  always chosen. Returns rate sets by destinations.
- Tested with a made-up model of the tortoise form (age at maturity from
  temperature, clutch size and breeding probability from climate) against
  the rates computed by hand and `do_aas_exact_vec()`.

Density as a covariate needs nothing new here: the projection will pass
current numbers in `data`.

### Stochastic projection built (2026-12-24)

Kevin approved the design and the names on 2026-12-24. In `R/project.R`.

- **`project_year(N, rates, index = NULL, cap = NULL)`**: numbers by class
  (populations by classes) and a rate table in; next year's numbers and the
  year's events out (`breeders`, `births`, `recruits`, `deaths`, `blocked`).
  Order: breeders (binomial on `frac_repro`), births (one Poisson per
  population on breeders x `fec`), share among newborn classes, first-year
  survivors (binomial on `fys`); then one fate per animal (binomial
  survival, destinations by conditional binomials); then the ceiling; then
  recruits are added. Draws are made only where there are animals.
- **Rates to populations.** One rate set per population, one for all, or
  `index`; `index` may be `NA` for an empty population, so rate sets can be
  built for occupied populations only, as the tortoise model does.
- **Ceiling.** `cap = list(class, n)`: survivors arriving from other classes
  enter while there is room under `n` after the class's own survivors; the
  rest stay in their class of origin (several origins share the room by
  hypergeometric draws). Recruits are not capped. Refused where an origin
  class cannot be stayed in, which is every unrolled model: the open
  question about ceilings for unrolled models stands.
- **Survival that depends on breeding.** Optional rate-table element
  `surv_repro` (new last argument of `rate_table()`): breeders survive at
  `surv_repro`, the rest at `surv`. `rate_matrix()`, `lambda_rates()` and
  `r0_rates()` use the weighted average (internal `surv_mean()`). Breeder
  and non-breeder classes remain the way to carry breeding status between
  years. The builders do not fill `surv_repro` yet.
- **`project_rates(N, rates, years, index, cap, after, keep)`**: `rates` is
  a table, a list by year, or a function of the year and the numbers that
  returns a table or a list with `rates`, `index`, `cap`. `after` is a
  user step each year (dispersal, harvest). Kept by default: class totals by
  year, events by year, final numbers; `keep = "all"` or a function for
  more. Result has class `mpm_projection`.
- **Dead classes.** A warning when animals are in a class with no survival
  and no breeding in their rate set (an age class past that population's
  maximum age).
- **Checks.** Conservation with no births or deaths; means equal to the
  matrix times the numbers and variances equal to theory (200,000
  populations); the same distribution as the tortoise model's
  `do.stoch.proj()` with and without a ceiling (means, variances and the
  distribution of adults); ceilings never exceeded by arrivals; breeding-
  dependent survival; rates by index, list and function. `do_unroll()` is
  still bit-identical on the snapshot.
- **Speed** (re-timed 2026-12-24 after the breeder draw was skipped where
  every animal breeds; the first figures, 0.8 s against 0.25 s, predate
  that). Per year, rate building and the draw together, tortoise functions
  against MPM: 15.8 against 15.0 ms at 4,124 populations (the number of
  occupied cells at the start of a tortoise run), 394 against 370 ms at
  100,000, 1.28 against 1.18 s at 327,017. The draw alone is 1.8 times
  slower in MPM (148 against 82 ms at 327,017: one more binomial for
  first-year survival, and the event tallies), but rate building takes
  about twelve times as long as the draw and is 15% faster in MPM. In the
  tortoise runs the projection block is about 1 s a year and dispersal
  about 2 s, mostly raster reading and writing, so neither difference is
  visible there.

Not built: good and bad years generated inside MPM, movement among
populations, first-year survival as named steps, ceilings for unrolled
models, a test inside the tortoise simulation itself (needs its rasters and
dispersal).

### Ceiling on breeders, for any model (2026-12-24)

Kevin chose on 2026-12-24 to build a ceiling on breeders with two survival
options for the animals held back. **Both options are realistic
alternatives and neither is the preferred one** (Kevin, 2026-12-24); which
applies depends on the species.

- **`cap = list(breeders = TRUE, n = )`** in `project_year()` and
  `project_rates()`. The would-be breeders of each class are drawn as usual;
  above `n`, that many are chosen at random among them (hypergeometric
  across classes) and the rest do not breed this year. Nobody dies of
  crowding. Works for every rate table, including unrolled ones, which the
  ceiling on a class cannot handle. Breeders are chosen afresh each year.
- **Held back, survival of their class.** The default table from
  `rates_unroll()`: an animal that does not breed survives like any other of
  its age.
- **Held back, juvenile survival.** `rates_unroll(by_breeding = TRUE)` puts
  adult survival in `surv_repro` and juvenile survival of the age in `surv`
  (past the last juvenile age: the survival of the last juvenile stage,
  reduced in old age in step with adult survival). The pooled survival of an
  age is already the average of the two weighted by the share mature, so the
  matrix, lambda and R0 are unchanged (checked to 1e-12). This is the
  nearest equivalent of the tortoise stage model's rule.
- **Expected numbers** with a ceiling of 100 breeders (juvenile survival
  0.85, adult 0.96, 12 juvenile years, recruitment 0.5 per female; made-up
  rates): 286 animals not yet of breeding age and 100 breeders under both;
  78 waiting under the first option and 21 under the second. Time to refill
  after losing half the breeders: under 1 year and 8 years (the tortoise
  stage model: 23 years, because it matures a fixed small share of all
  juveniles). A 300-year stochastic run of 400 populations reproduces the
  waiting pools to within 5%.
- **Not built: tracked maturity** (immature by age plus adult, maturation
  as an event, established breeders keep their place). Same expected
  numbers as the second option when the juvenile period is fixed. It needs
  the tracked builder, a ceiling on a group of classes and the rule that an
  animal with no room takes its other destination.

### What belongs in MPM and what in a project's own code (Kevin, 2026-12-24)

Kevin on the trout model: the differences in life history between stream
residents and adfluvial fish may need features and checks that are not
general, so care is needed over what goes into MPM and what stays as custom
code in the trout simulator.

Working rule (proposed, to confirm with Kevin):

- **MPM holds mechanisms**, each small and usable by a second species
  without renaming anything: the rate table, classes with labels, one fate
  per animal, ceilings, survival by breeding status, movement among named
  populations, the yearly loop and its hooks.
- **A project holds its life history**: which classes exist and what they
  mean (resident and adfluvial forms, lake and stream), the rules for
  switching between forms, checks that only make sense for that structure,
  and the functions from covariates to rates. These reach MPM through
  `rate_table()`, a rates function and the `after` step.
- **Before adding a feature for the trout model**, list what its simulator
  needs and sort each item into: already expressible with a rate table;
  general and worth adding to MPM; or specific and left in the trout code.

### Breeding and non-breeding classes: helper put off (Kevin, 2026-12-24)

Kevin decided on 2026-12-24 to put off a helper that builds separate
breeding and non-breeding classes.

- **Already possible by hand.** A table from `rate_table()` with juvenile,
  non-breeder and breeder classes works in the projection and in
  `lambda_rates()`, and a ceiling on the breeder class lets established
  breeders keep their place, because only arrivals are held back (tested
  2026-12-24).
- **Needed when this year's breeding depends on last year's**: skipped
  breeding, carry-over costs of breeding, first-time against experienced
  breeders, estimates from multistate mark-recapture. Desirable for
  territories with floaters. Adds nothing for annual breeders such as the
  tortoise.
- **Missing**: the helper, and a ceiling when breeding status is crossed
  with age classes.
- **Revisit** once the trout simulator's needs are sorted; a first version
  belongs in the trout code through `rate_table()`.

### Trout simulator: what it needs, sorted (2026-12-24)

From a read of the trout project's `lct_rates()`, `project_rates()` and
`simulatePopulation()` (its repository, read only; no data or estimates
taken). Sorted by the rule above. To confirm with Kevin.

**Already expressible with what MPM has**

- Lake and stream rate tables: eight classes (four size classes by sex),
  growth of one or two classes, two newborn classes with shares, breeding
  share, fecundity. `lct_rates()` already returns MPM's layout.
- Resident and adfluvial life histories: they are populations (lake, stream
  reaches) with different rate sets, chosen by `index`. The switch between
  them is movement. No special feature is needed for the life histories
  themselves.
- Survival that differs for spawners: `surv_repro`. The trout code averages
  the two rates; MPM can draw them apart.
- Rates by year and replicate from covariates and posterior draws; rates
  switched when a population is over its limit: the rates function of
  `project_rates()`.
- Spawners by class each year (for comparison with trap counts): the
  `breeders` event.
- Lambda of a rate set: `lambda_rates()`.

**General, to add to MPM**

- Movement among named populations by class (stream to lake outmigration;
  recruits of lake spawners placed in the reaches where they were born).
- First-year survival as named steps (egg to hatch, hatch to age 1), with
  the numbers after each step returned.

**General but small; not now**

- Removal or addition of a given number of animals (harvest, stocking,
  translocation). The `after` step does it in a few lines.
- A ceiling on recruits. The form of density dependence is unresolved with
  the trout project's advisors.

**Stays in the trout code**

- Water years: correlated lake level and streamflow with trends; the year
  effect shared by survival rates.
- The functions from covariates and parameter draws to rates, and the caps
  and fixed effects in them.
- Dry reaches emptied; low-water rules; the "over the limit" rates.
- New fish entering the lake from an estimated series (`recruit_entry`).
- Starting numbers and the split by sex.

**Found while sorting, fixed 2026-12-24**: with `surv_repro`, a class with
a breeding share and no fecundity (males that spawn) was never drawn as
breeding, so all its animals survived as non-breeders while the matrix used
the weighted average. Breeders are now drawn in such classes when
`surv_repro` is given. A ceiling on breeders counts classes with fecundity
only.

### Movement and named first-year steps built (2026-12-24)

Kevin approved the names `move_year()` and `fys_steps` and the design on
2026-12-24.

- **`move_year(N, move)`** (`R/move_year.R`, exported). `move` is a data
  frame of routes (`from`, `to`, `prob`, optional `class`; `to = NA` is a
  route out of the populations; animals not sent anywhere stay) or an array
  of origin by destination by class with staying on the diagonal. One
  multinomial per origin and class, so animals are conserved. Returns `N`,
  `moved` (origin by destination by class) and `lost`. It loops over
  populations and classes: for tens of populations, not a lattice.
- **`after` in `project_rates()`** may take a third argument, the year's
  result from `project_year()`, so the year's recruits can be moved apart
  from older animals. Functions of two arguments work as before.
- **`fys_steps`** (last argument of `rate_table()`): a named vector, or a
  matrix of rate sets by steps. `fys` may be left out; if given it must
  equal the product, so the steps are the same for every newborn class.
  `project_year()` draws the steps in turn before the split among newborn
  classes and returns `steps` (population by step); `project_rates()` adds
  one column per step to `events`. The matrix, lambda and R0 use `fys`.
- **Checks**: movement conserves animals exactly and matches the
  probabilities in mean and variance; the two forms of `move` agree; with
  steps, recruits have the same mean and variance as without; a made-up
  lake and stream model (two rate sets, three populations, two sexes,
  breeder survival, recruits of lake fish placed in the reaches, small fish
  moving down to the lake) matches its expected numbers over 3,000 repeats.
- **Simplification**: recruits are moved after first-year survival, at the
  rates of the population where their parents live. Moving them between
  steps needs the recruit draw split up; left until a case needs it.
- **Not built**: a check for animals moved into a population where their
  class has no survival (the projection's warning catches them the next
  year); steps that differ among newborn classes.

## Vignette for rate tables and projection (2026-12-24)

`vignettes/rate-tables.Rmd`, written while the trout simulator is being
updated in its own thread (Kevin, 2026-12-24: the trout smoke test waits
until he says the simulator is ready). All examples are made up.

- Covers the three steps, the builders, `vital_rates()` with covariates, a
  hand-built size model, `project_year()`, `project_rates()` with yearly
  variation and density dependence through a rates function, both ceilings
  (the two survival options presented as alternatives), first-year steps,
  and `move_year()` in the `after` step with a lake and a creek.
- The sections on first-year steps and movement come last, because those
  interfaces may change once tried in the trout simulator.
- To revise when built: generated environmental variation, life-history
  outputs for rate tables.

## Trout simulator side by side with MPM (2026-12-31)

Kevin, 2026-12-31: the trout simulator has mostly settled; run the
side-by-side test. Script: `dev/trout_side_by_side.R`. It reads the trout
project's code at `E:/GIT/LCT_PVA` (head `adef4f0`) and uses only the
made-up inputs of its `tests/testthat/helper-synthetic.R`. No Summit Lake
data or estimates are read, and nothing is written to that folder.

Three versions of the three-group stream model (`scen$stream3`) with
crowding, a stream ceiling, the Beverton-Holt limit on new lake fish,
harvest with a pause rule and a North Channel share:

- **A** the simulator as it is.
- **B** the simulator with `project_rates()`, `stream3_year()` and
  `rates_to_matrix()` replaced by name with wrappers round `project_year()`
  and `rate_matrix()`. Everything else is the simulator's own code. Full
  scenario: random water years, forks dry one year in five.
- **C** the model rebuilt with MPM: one rate table over 16 classes (8 lake,
  8 stream), one rate set for the lake and one per reach, `project_rates()`
  with a rates function (covariates, year effects, bad-rates switch,
  crowding), and an `after` step with `move_year()`, the stream ceiling, the
  entry limit and harvest. Compared with A on fixed water years.

Results, 1,000 runs of 25 years, eight groups of fish by year (200
comparisons of means each), repeated with a second set of seeds:

| Comparison | Largest z | Share of z over 2 |
|---|---|---|
| A against A, other seeds | 3.05, 2.90 | 0.13, 0.04 |
| A against B | 2.15, 3.87 | 0.01, 0.065 |
| A against A, fixed water years | 4.06, 2.97 | 0.035, 0.065 |
| A against C | 2.11, 2.57 | 0.01, 0.015 |

Median ratio of standard deviations 0.99 to 1.01 in every group. The 3.87
(forks, year 1) did not recur in two runs of 8,000 (z 0.92 and 1.46). B and
C differ from A no more than A differs from itself.

What the test showed about fitting the two together:

- `lct_rates()` repeats a destination where a class cannot grow further;
  a rate table lists each destination once. A few lines merge them
  (`once()` in the script).
- The limit on new lake fish needs the fish that grew out of the smallest
  class. `project_year()` now returns `survivors` (population by class by
  destination, laid out like `to`), added for this.
- Stream fish leaving for the lake: their destination class is the lake's
  smallest class, and `move_year()` moves that class to the lake. Fry of
  lake spawners are born into the stream's fry class (first-year survival
  in the lake rate set is hatching only) and placed in the reaches by
  `move_year()`. No change to MPM was needed.
- The trout project's own `project_rates()` masks MPM's when both are
  loaded; the script calls `MPM::project_rates()`.
- **Speed**: per run of 25 years, A 0.014 s, B 0.073 s; on fixed water
  years A 0.010 s, C 0.032 s. MPM is three to five times slower here,
  because each call handles one small population and builds and checks a
  rate table. Running the replicates together as rows was not tried;
  `move_year()` loops over populations, so it would need work first.
- Not covered in C: dry reaches, Snow Creek as its own system, a limit that
  varies between years. B covers dry reaches. Survival by breeding status
  (`surv_repro`) was not used, to keep the same distribution as the
  simulator, which averages the two.

## Environmental variation: shape agreed (2026-12-31)

Kevin, 2026-12-31: no further work on the trout simulator for now; start on
environmental variation. He agreed to the following (tentative, like the
rest; names not yet approved, nothing built).

- Two tools and no new projection function: a generator of standard normal
  deviates by year, population and named effect, drawn before the
  projection (working name `year_effects()`), and mapping functions used in
  `vital_rates()` formulas (working names `vary_beta()`, `vary_lnorm()`,
  `vary_gamma()`, `vary_from()` for a set of estimated values).
- Rates are tied together through named effects that several rates may
  share, with a correlation among effects.
- Among populations: one number (the regional share) or a matrix.
- A `groups` argument: rows in a group are correlated, groups are
  independent (rows as replicates).
- In time: one AR(1) coefficient per effect.
- A spread that cannot be attained with the mean is an error.
- Catastrophes (a yes-or-no event with its own probability, local or
  regional) and parameter uncertainty (one draw per replicate) use the same
  mechanism; first version or later not settled.
- Left out for now: estimating means, spreads and correlations from data.

Kevin added that the tortoise model needs two things first listed as left
out: **age at maturity that varies between years**, and possibly **spatial
noise on a lattice**. Under discussion:

- Age at maturity by year. A stage model has no ages within the juvenile
  stage, so a year's duration applies to every juvenile that year
  (`rates_aas()` with a `dur1` that changes by year already does this, and
  is what the tortoise model does with `t = thisMA`). An age model under
  pooled maturity likewise takes the year's share mature at each age; it
  needs a fixed number of age classes across years, which `rates_unroll()`
  does not yet offer without a maximum age. Neither remembers that a cohort
  matured early; that needs tracked maturity with a yearly chance of
  maturing.
- Lattice noise. A correlation matrix is impossible for 327,000 cells.
  Proposed: deviates drawn exactly at a coarse grid of knots and
  interpolated to the cells from their coordinates, rescaled to unit
  variance, plus an optional regional share and a local share. Stored at
  the knots (small) and interpolated for the year asked for.

Decided by Kevin, 2026-12-31:

- For the tortoise model, age at maturity varies between years through
  temperature alone for now; no random year effect on it.
- The same-year rule is accepted: the year's duration applies to every
  juvenile that year. `rates_aas()` already does this, so nothing is built
  for it. Tracked maturity stays a separate, later builder.
- Not answered yet: whether there is a basis for the correlation range and
  the size of year effects on the lattice, or whether they are scenario
  inputs.

### Year effects built (2026-12-31)

Kevin approved the names `year_effects()`, `vary_beta()`, `vary_lnorm()`,
`vary_gamma()` and `vary_from()` and the first build on 2026-12-31.

- `year_effects(years, pops, effects, cor, pop_cor, ar, groups)` in
  `R/year_effects.R` returns a list with one data frame per year
  (populations by effects), class `mpm_year_effects`; `z[[year]]` is the
  `data` of a `vital_rates()` model. Each year's new part is correlated
  among effects (`cor`) and among populations (`pop_cor`: one number within
  `groups`, or a matrix), then an AR(1) step per effect, stationary from
  year 1. With different `ar` for two effects, `cor` is the correlation of
  the new parts and the effects are slightly less correlated (documented).
- `vary_beta(z, mean, sd)`, `vary_lnorm()`, `vary_gamma()`: quantile
  mapping to a rate with that mean and standard deviation; an unattainable
  spread for a probability is an error. `vary_from(z, values, smooth)`
  takes one of the given values (or interpolates).
- Defaults chosen without asking: `pop_cor = 0` (rows independent) and all
  rows in one group.
- Checks: means, standard deviations and all three correlations recovered;
  mapped rates have the mean and spread asked for; used in a
  `vital_rates()` model and a projection. The vignette's hand-written year
  effects were replaced; its example now keeps the mean rates, and
  extinction over 50 years is about 12% against 8 to 10% at constant rates
  (populations of 12, where chance among individuals dominates).
- Not built: the lattice field, catastrophes, parameter uncertainty.

### Catastrophes and parameter uncertainty: proposal (2026-12-31)

Kevin chose these as the next build on 2026-12-31. Proposed, not yet
approved; names are for Kevin to approve.

Both reuse `year_effects()`: a catastrophe is an effect below a threshold,
and an uncertain parameter is a value drawn once and kept for every year.

- **Catastrophes.** `vary_event(z, prob)` is `TRUE` in the share `prob` of
  years (the lowest values of `z`), for use in a formula:
  `as = ~ vary_beta(surv, 0.96, 0.03) * ifelse(vary_event(fire, 0.05), 0.5, 1)`.
  The event is an effect like any other, so `cor` makes it more likely in
  poor years and `pop_cor` makes it local (0), regional (1) or in between.
  Severity is written in the formula and may follow another effect.
- **`pop_cor` one per effect.** Needed so that a regional catastrophe can
  sit beside partly local years. The matrix form stays shared by all
  effects.
- **Parameter uncertainty.** `draw_effects(reps, effects, cor, each,
  draws)`: one row per row of the projection, constant within a replicate.
  Either standard normal values per named parameter, turned into values by
  the `vary_*()` functions with the estimate and its standard error
  (`vary_beta(u_as, 0.96, 0.01)` as the `mean` of the yearly call), or with
  `draws` (a data frame of posterior or bootstrap draws) one whole row per
  replicate, which keeps the joint distribution.
- **`fixed` in `year_effects()`.** A last argument: a data frame with one
  row per population whose columns are added unchanged to every year, so
  that `z[[year]]` holds the year effects, the events and the parameter
  draws together.
- Left out: effects of a catastrophe that last into later years; removal of
  animals by an event (the `after` step can read `z[[year]]`); estimating
  the frequency or severity from data.

### Catastrophes, parameter sets and a ceiling on the total: built (2027-01-01)

Kevin approved the proposal above and the names `vary_event()` and
`draw_effects()` on 2026-12-31, with these additions: several runs of each
parameter set, a Latin hypercube for global sensitivity analysis, no
correlated hypercube for now, and a ceiling on the total population size
with removal at random.

- `vary_event(z, prob)` and `vary_unif(z, min, max)` in
  `R/year_effects.R`; `pop_cor` in `year_effects()` may be one value per
  effect (same random numbers as before for one value); `fixed` is its last
  argument.
- `draw_effects(sets, effects, cor, each, draws, lhs)`: one row per row of
  the projection, column `set` first. Plain draws with `cor`; with
  `lhs = TRUE` one value in each of `sets` slices of equal probability per
  effect, paired at random, and `cor` other than 0 is an error; with
  `draws` whole rows, without repeats while there are enough rows. `each`
  is a count of rows per set (runs, populations or both) and `set` is the
  label. The first argument is `sets`, not `reps` as first proposed.
- `cap = list(total = TRUE, n = , classes = )` in `project_year()`: applied
  last, after first-year survivors are added; animals over the ceiling are
  removed by multivariate hypergeometric draws, every animal equally
  likely; returned as `removed` (population by class), and as a `removed`
  column of `events` in `project_rates()`. It runs before the `after` step,
  so movement can take a population above its ceiling until the next year.
- Kevin, 2027-01-01: a vector of weights by class for removal over the
  ceiling (stage-specific mortality) may be wanted later. Not built.
- Fixed in passing: `cap$class` partially matched `classes`; the code now
  uses `cap[["class"]]`.
- Not built: correlated Latin hypercube (Iman and Conover), lasting effects
  of a catastrophe, the lattice field, analysis of sensitivity results.

### Result summaries (2027-01-01)

Kevin asked for the standard PVA outputs on 2027-01-01. Built as a
`summary()` method, so no new function name was needed.

- `project_rates(keep = "sizes")` stores population size by row and year
  (a matrix; far smaller than `keep = "all"`). The default stays
  `"totals"`.
- `summary(out, threshold = 0, by, groups, classes, probs)` returns
  `by_year` (year, runs, `below`, `ever`, mean, lower, median, upper),
  `final` (its last year), `time` (first year at or below the threshold
  per run, `NA` if never) and `threshold`. A run counts when its size is
  `threshold` or less. `groups` adds the populations of a run before
  summarising; `by` gives one summary per label (the `set` column of
  `draw_effects()`); `classes` counts some classes and needs
  `keep = "all"`.
- Chosen without asking: "at or below" rather than "below" the threshold;
  limits at 5% and 95%; the element names.
- Not built: occupancy (share of a run's populations still present),
  summaries by class, analysis of which parameters matter.

### Names for functions that take a rate table (2027-01-01)

Kevin, 2027-01-01: `project_rates()` reads as projecting rates. His rule:
a function that takes a rate table ends in `_from_rates`, as
`rates_from_matrix()` already does the other way. Renamed on that day (no
aliases, nothing released used the old names; earlier sections of this
plan keep the old names):

| Old | New |
|---|---|
| `project_rates()` | `project_from_rates()` |
| `project_year()` | `project_step()` |
| `lambda_rates()` | `lambda_from_rates()` |
| `r0_rates()` | `r0_from_rates()` |

- `project_step()` stays exported, outside the rule: it is the single step
  of `project_from_rates()`, for simulators with their own loop (the
  tortoise and trout tests call it).
- Kevin also raised that a year should not be built into the time step.
  The projection does not depend on the length of a step; the names and
  wording do. Still open: `rate_matrix()` to `matrix_from_rates()`;
  `move_year()` (`move_step()`, `move_pop()`); `year_effects()`
  (`env_effects()` or other); the argument `years` to `steps`; `by_year`
  and `year` in `summary()`; an option for one draw of year effects to
  last several steps (seasonal models). Life-history outputs for rate
  tables would follow the rule (`gen_time_from_rates()`).
