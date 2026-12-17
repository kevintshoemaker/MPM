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
