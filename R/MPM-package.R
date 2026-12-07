#' MPM: Matrix Population Models for Stage-Structured Populations in R
#'
#' Provides tools for constructing and comparing age- and stage-based matrix
#' population models (MPMs). Implements three methods for handling stage
#' duration, when stages are defined in terms of age:
#'
#' - **Unroll** ([do_unroll()]): converts age-based stages into a full
#'   age-based Leslie matrix, supporting variable stage durations,
#'   within-stage survival ramps, fecundity that changes with age, and adult
#'   senescence with a maximum age. This is the recommended method.
#' - **AAS** (Asymptotic Age-within-Stage; [do_aas()]): the stage-based method
#'   described by Kendall et al. (2019), with lambda solved exactly.
#' - **FAS** (Flat Age-within-Stage; [do_fas()]): simple but biased method,
#'   included for legacy comparisons.
#'
#' [mpm()] builds a model in one call and prints its summary. For matrices
#' from [do_unroll()], [lambda_mpm()] returns the population growth rate,
#' [r0_mpm()] the lifetime replacement rate (R0), [gen_time_mpm()] the
#' generation time, [stable_age_mpm()] the stable age distribution,
#' [repro_value_mpm()] the reproductive values and [life_expect_mpm()] the
#' life expectancy, all without an eigen-decomposition. [sens_mpm()] gives
#' the sensitivity and elasticity of lambda to each input. [gen_scen()]
#' packages the inputs, [ramp_fun()] builds survival ramps, and [vari_dur()]
#' builds the distribution of a variable stage duration.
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
