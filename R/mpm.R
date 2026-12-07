# One-call interface ---------------------------------

#' Build a matrix population model in one call
#'
#' Takes life-history parameters as plain numbers (or data frames, for the
#' optional features), builds the matrix, and returns it with its inputs
#' attached, so that printing it shows the population growth rate, lifetime
#' replacement and generation time. It combines [gen_scen()] with
#' [do_unroll()], [do_aas()] or [do_fas()].
#'
#' @details
#' The result is an ordinary numeric matrix with class `"mpm"` added, and can
#' be passed to [lambda_mpm()], [r0_mpm()], [gen_time_mpm()],
#' [stable_age_mpm()], [repro_value_mpm()], [life_expect_mpm()] and
#' [sens_mpm()], or to any function that takes a matrix. `summary()` returns
#' the headline numbers as a named vector. Printing shows the summary rather
#' than the entries; use `unclass(x)` or `x[, ]` for the plain matrix.
#'
#' @inheritParams gen_scen
#' @param fysurv Numeric scalar. First-year survival probability (birth to
#'   age 1). Alternatively a list made by [gen_scen()], in which case the
#'   next five arguments are not needed.
#' @param ramp Logical. Only used when `jsurv` is a vector: whether juvenile
#'   survival ramps within each stage. Default `FALSE`.
#' @param method Character. `"unroll"` (the default and recommended method),
#'   `"aas"` or `"fas"`.
#'
#' @return A square numeric matrix of class `"mpm"`, with attributes `scen`
#'   (the inputs, as returned by [gen_scen()]) and `method`.
#'
#' @seealso [do_unroll()], [gen_scen()], [sens_mpm()]
#'
#' @examples
#' m <- mpm(fysurv=0.45, jsurv=0.75, asurv=0.96, fec=1.5, dur=9)
#' m
#' summary(m)
#' sens_mpm(m)
#'
#' # Survival ramp, variable age at maturity and a maximum age of 60
#' mpm(fysurv = 0.45,
#'     jsurv  = data.frame(mean = 0.75, min = 0.5),
#'     asurv  = data.frame(mean = 0.96, old_age = 60, max_age = 60),
#'     fec    = 1.5,
#'     dur    = data.frame(dur = 9, min = 6, max = 13))
#'
#' @export
mpm <- function(fysurv,jsurv,asurv,fec,dur,ramp=FALSE,method=c("unroll","aas","fas")){
  method = match.arg(method)
  sc = if(is.list(fysurv) && !is.data.frame(fysurv)) fysurv else gen_scen(fysurv,jsurv,asurv,fec,dur,ramp)
  if(!all(c("fysurv","jsurv","asurv","fec","dur")%in%names(sc))) stop("a scenario list must come from gen_scen()")
  fun = switch(method, unroll=do_unroll, aas=do_aas, fas=do_fas)
  m = fun(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur)
  structure(m, scen=sc, method=method, class=c("mpm",class(m)))
}

#' @describeIn mpm Lambda, R0, generation time (stable and cohort) and life
#'   expectancy at age 1, as a named numeric vector. Only lambda is available
#'   for the stage-based methods.
#' @param object,x An object returned by `mpm()`.
#' @param ... Not used.
#' @export
summary.mpm <- function(object,...){
  m = unclass(object)
  if(!identical(attr(object,"method"),"unroll")) return(c(lambda=max(Re(eigen(m,only.values=TRUE)$values))))
  c(lambda=lambda_mpm(m), R0=r0_mpm(m), gen_time=gen_time_mpm(m),
    gen_time_cohort=gen_time_mpm(m,"cohort"), life_expect=life_expect_mpm(m))
}

#' @describeIn mpm Prints the size of the matrix and the summary.
#' @export
print.mpm <- function(x,...){
  s = summary(x)
  meth = attr(x,"method")
  cat("Matrix population model, pre-breeding census\n")
  cat("  method: ", meth, ", ", nrow(x), if(meth=="unroll") " age" else " stage", " classes\n", sep="")
  lab = c(lambda="lambda", R0="lifetime replacement (R0)", gen_time="generation time, stable (years)",
          gen_time_cohort="generation time, cohort (years)", life_expect="life expectancy at age 1 (years)")
  for(k in names(s)) cat("  ", format(lab[[k]],width=34), format(signif(s[[k]],5)), "\n", sep="")
  invisible(x)
}
