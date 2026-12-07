#' MPM: Matrix Population Models for Stage-Structured Populations in R
#'
#' Provides tools for constructing and comparing age- and stage-based matrix
#' population models (MPMs). Implements three methods for handling stage
#' duration, when stages are defined in terms of age:
#'
#' - **Unroll** ([do_unroll()]): converts age-based stages into a full
#'   age-based Leslie matrix, supporting variable stage durations,
#'   within-stage survival ramps, and adult senescence with a maximum age.
#'   This is the recommended method.
#' - **AAS** (Asymptotic Age-within-Stage; [do_aas()]): the stage-based method
#'   described by Kendall et al. (2019), with lambda solved exactly.
#' - **FAS** (Flat Age-within-Stage; [do_fas()]): simple but biased method,
#'   included for legacy comparisons.
#'
#' For matrices from [do_unroll()], [lambda_mpm()] returns the population
#' growth rate and [r0_mpm()] the lifetime replacement rate (R0), both without
#' an eigen-decomposition. [gen_scen()] packages the inputs, [ramp_fun()]
#' builds survival ramps, and [vari_dur()] builds the distribution of a
#' variable stage duration.
#'
#' All methods assume a **pre-breeding census** model.
#'
#' @references
#' Kendall, B.E., Fujiwara, M., Diaz-Lopez, J., Schneider, S., Voigt, J. and Wiesner, S., 2019.
#' Persistent problems in the construction of matrix population models.
#' *Ecological modelling*, 406, pp.33-43.
#'
#' @keywords internal
#' @importFrom stats optimize
"_PACKAGE"
