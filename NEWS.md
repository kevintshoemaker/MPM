# MPM (development version)

* New `lambda_mpm()` returns lambda for a `do_unroll()` matrix by solving the 
  Euler-Lotka equation directly, without an eigen-decomposition (about 50 
  times faster than `popbio::lambda()` on a 120 x 120 matrix).
* New `r0_mpm()` returns lifetime replacement (R0) for a `do_unroll()` matrix.

* `do_aas()` now solves for lambda exactly, as the root of the Euler-Lotka 
  equation, instead of iterating to a tolerance of 1e-6. Matrix entries change 
  by up to about 1e-6 where the old loop converged. Inputs on which the old 
  loop oscillated or hung (long juvenile stage with juvenile survival above 
  adult survival) now return the correct matrix.
* `do_aas()`: the transition fraction when juvenile survival equals lambda is 
  now `1/t` (the correct limit) rather than 0.5.
* `do_aas()` and `do_fas()` now warn when `old_age` and `max_age` are supplied, 
  since both methods ignore them.
* `do_unroll()` no longer errors when there is more than one juvenile stage 
  (R >= 4.2).

# mpmR 0.2.0

* Reimagined `do_unroll()` to allow survival ramp to start at the previous 
  stage's survival rate OR at a user-specified minimum value.
* Added `ramp_fun()` as an exported function with full documentation.

# mpmR 0.1.0

* Initial implementation of `do_unroll()` with ramp using maximum entropy 
  distribution, monotonically increasing or decreasing between fixed 
  min and max survival with fixed mean.
* Implemented `do_aas()`, `do_fas()`, and supporting functions.

# Notes
This package currently assumes only one reproductive stage (adult) but this could be relaxed in the future.
For now, we assume a pre-breeding census model. Therefore "fecundity" terms must always include survival of newborns to age 1.
I may implement post-breeding census model but I'm reluctant because it will inevitably add confusion!
However, I think if we can design a way to input parameters that is clear in either model, then we can potentially include an argument for constructing pre- vs post-breeding census matrices


