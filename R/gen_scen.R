#' Build a scenario list for MPM functions
#'
#' A convenience wrapper that turns life-history parameters given as plain
#' numbers into the data frames that [do_unroll()], [do_aas()] and [do_fas()]
#' expect. The elements of the returned list are passed to those functions
#' one by one, as in the examples.
#'
#' @details
#' The life cycle has one or more juvenile stages followed by a single adult
#' stage, and only adults reproduce. The models use a pre-breeding census, so
#' the youngest class is age 1 and first-year survival is applied to
#' fecundity, not to a class of its own.
#'
#' @param fysurv Numeric scalar. First-year survival probability (birth to
#'   age 1).
#' @param jsurv Either a numeric vector of mean annual juvenile survival
#'   rates (one per juvenile stage) or a data frame with one row per juvenile
#'   stage and columns `mean` and, for a survival ramp, `min`: the survival at
#'   the start of the stage, or `NA` to start from the survival of the
#'   previous stage.
#' @param asurv Either a numeric scalar (annual adult survival probability)
#'   or a one-row data frame with columns `mean`, `old_age` (age when
#'   senescence begins) and `max_age` (maximum age). Adult survival is `mean`
#'   up to `old_age` and then declines linearly to 0 at `max_age`. Set
#'   `old_age` equal to `max_age` for constant adult survival with a hard
#'   maximum age. Only [do_unroll()] uses `old_age` and `max_age`.
#' @param fec Numeric scalar. Annual fecundity: female offspring per adult
#'   female per year, before first-year survival. For fecundity that changes
#'   with age, a data frame with columns `age` and `fec` (see [do_unroll()]).
#' @param dur Either a numeric vector of stage durations in years (one per
#'   juvenile stage) or a data frame with one row per juvenile stage and
#'   columns `dur` (mean), `min` and `max` for variable stage durations, and
#'   optionally `sd` for their standard deviation. See [vari_dur()] for how
#'   the distribution of durations is built. A list of duration
#'   distributions, as described for argument `t` of [do_unroll()], is passed
#'   on unchanged. Age at first reproduction is `sum(dur) + 1`.
#' @param ramp Logical. Only used when `jsurv` is a vector. If `TRUE`,
#'   juvenile survival ramps within each stage, starting from the survival of
#'   the previous stage (first-year survival for the first stage) and
#'   matching the specified mean. If `jsurv` is a data frame this argument is
#'   ignored: a ramp is used when the data frame has a `min` column.
#'
#' @return A named list with elements `fysurv` (numeric), `jsurv` (data
#'   frame), `asurv` (data frame), `fec` (numeric) and `dur` (data frame),
#'   corresponding to the arguments `fys`, `js`, `as`, `f` and `t` of
#'   [do_unroll()], [do_aas()] and [do_fas()].
#'
#' @examples
#' # Single juvenile stage, fixed duration, no ramp
#' scen <- gen_scen(
#'   fysurv = 0.45,
#'   jsurv  = 0.75,
#'   asurv  = 0.96,
#'   fec    = 1.5,
#'   dur    = 9,
#'   ramp   = FALSE
#' )
#'
#' mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
#'
#' # Two juvenile stages with survival ramp
#' scen2 <- gen_scen(
#'   fysurv = 0.45,
#'   jsurv  = data.frame(mean = c(0.5, 0.8), min = c(0.25, 0.65)),
#'   asurv  = 0.95,
#'   fec    = 2.29,
#'   dur    = c(3, 4),
#'   ramp   = TRUE
#' )
#'
#' # Variable age at maturity and a maximum age of 60
#' scen3 <- gen_scen(
#'   fysurv = 0.45,
#'   jsurv  = 0.75,
#'   asurv  = data.frame(mean = 0.96, old_age = 60, max_age = 60),
#'   fec    = 1.5,
#'   dur    = data.frame(dur = 9, min = 6, max = 13),
#'   ramp   = FALSE
#' )
#'
#' @export

gen_scen <- function(fysurv,jsurv,asurv,fec,dur,ramp){
  if(is.vector(asurv)) asurv = data.frame(mean=asurv)
  if(is.numeric(dur)) dur = data.frame(dur=dur)
  # nst = length(jsurv) + 1
  if(is.vector(jsurv)){
    if(ramp){
      jsurv = data.frame(mean=jsurv,min=as.numeric(NA))   # the NA means that the ramp by default starts at the previous max value
    }else{
      jsurv = data.frame(mean=jsurv)
    }
  }
  scen <- list()
  scen$fysurv = fysurv
  scen$jsurv = jsurv
  scen$asurv = asurv
  scen$fec = fec  # annual fecundity (assume pre-breeding census- this represents the number of new one-year-olds entering the population next year)
  scen$dur = dur  # duration of juvenile stage (mean, min, max)
  scen
}




