# Sensitivity of lambda to the inputs ---------------------------------

#' Shift every stage duration but one by zero, and one by `by` years
#'
#' Internal helper for [sens_mpm()]. Works on any accepted form of `t`:
#' the mean, minimum and maximum (or the whole distribution) of stage `s`
#' move together. Returns `NULL` if a duration would fall below one year.
#'
#' @inheritParams init_input_check
#' @param s Integer. Juvenile stage to shift.
#' @param by Numeric. Years to add.
#'
#' @return `t` with stage `s` shifted, or `NULL`.
#'
#' @keywords internal
shift_dur <- function(t,s,by){
  if(is.data.frame(t) && "prob"%in%names(t)) t = list(t)
  if(is.data.frame(t)){
    k = seq_len(min(ncol(t),3))
    t[s,k] = t[s,k]+by
    return(if(any(t[s,k]<1)) NULL else t)
  }
  x = t[[s]]
  if(is.data.frame(x)) x$dur = x$dur+by else x = x+by
  if(any((if(is.data.frame(x)) x$dur else x)<1)) return(NULL)
  t[[s]] = x
  t
}

#' Sensitivity and elasticity of lambda to the life-history inputs
#'
#' Reports how much the population growth rate from [do_unroll()] changes
#' when each input changes: first-year survival, the mean survival of each
#' juvenile stage, adult survival, fecundity, and the duration of each
#' juvenile stage. These are sensitivities to the quantities an ecologist
#' estimates, not to the entries of the matrix.
#'
#' @details
#' For the survival rates and fecundity, the sensitivity is the derivative of
#' lambda with respect to the input, found by a central difference of
#' relative size `h` (one-sided at 0 or 1), and the elasticity is the
#' proportional version, `(input / lambda) * sensitivity`: the percentage
#' change in lambda for a one percent change in the input. Everything else is
#' held fixed, including the starting value of a survival ramp.
#'
#' For stage durations the sensitivity is the change in lambda per extra
#' year in the stage, `(lambda(dur + 1) - lambda(dur - 1)) / 2`, or
#' `lambda(dur + 1) - lambda(dur)` when the stage cannot be a year shorter.
#' With variable durations the whole distribution is shifted. A longer
#' juvenile stage also delays maturity, so this is the effect of age at first
#' reproduction.
#'
#' When fecundity is a table by age, the whole table is scaled, so only the
#' elasticity is defined.
#'
#' First-year survival and fecundity always have the same elasticity, because
#' only their product enters the model.
#'
#' @inheritParams init_input_check
#' @param fys Numeric scalar. First-year survival (birth to age 1).
#'   Alternatively a model returned by [mpm()], in which case the next four
#'   arguments are not needed.
#' @param h Numeric scalar. Relative step for the differences.
#'
#' @return A data frame with one row per input and columns `parameter`
#'   (`fys`, `js1`, `js2`, ..., `as`, `f`, `t1`, `t2`, ...), `value`,
#'   `sensitivity` and `elasticity`.
#'
#' @seealso [do_unroll()], [lambda_mpm()]
#'
#' @examples
#' scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
#'                  fec=1.5, dur=9, ramp=FALSE)
#' sens_mpm(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
#'
#' @export
sens_mpm <- function(fys,js,as,f,t,h=1e-5){
  if(inherits(fys,"mpm")){
    if(!identical(attr(fys,"method"),"unroll")) stop("sens_mpm() needs a model built with the unroll method")
    sc = attr(fys,"scen")
    return(sens_mpm(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur,h=h))
  }
  lam = function(fys,js,as,f,t) lambda_mpm(do_unroll(fys,js,as,f,t))
  l0 = lam(fys,js,as,f,t)
  quiet = function(...) suppressWarnings(lam(...))
  # dlambda/dx for a probability or rate x, by central difference
  d1 = function(x,fun,top=1){
    e = h*max(x,1e-3)
    up = min(x+e,top); dn = max(x-e,0)
    (fun(up)-fun(dn))/(up-dn)
  }
  ns = nrow(js)
  ftab = is.data.frame(f)
  dm = dur_mean(t)$mean
  sj = sapply(1:ns, function(s) d1(js[[1]][s], function(x){ j = js; j[s,1] = x; quiet(fys,j,as,f,t) }))
  st = sapply(1:ns, function(s){
    up = shift_dur(t,s,1); dn = shift_dur(t,s,-1)
    if(is.null(dn)) quiet(fys,js,as,f,up)-l0 else (quiet(fys,js,as,f,up)-quiet(fys,js,as,f,dn))/2
  })
  sf = if(ftab) d1(1, function(k){ g = f; g$fec = g$fec*k; quiet(fys,js,as,g,t) }, top=Inf)
       else d1(f, function(x) quiet(fys,js,as,x,t), top=Inf)
  out = data.frame(
    parameter = c("fys", paste0("js",1:ns), "as", "f", paste0("t",1:ns)),
    value = c(fys, js[[1]], as$mean, if(ftab) 1 else f, dm),
    sensitivity = c(d1(fys, function(x) quiet(x,js,as,f,t)), sj,
                    d1(as$mean, function(x){ a = as; a$mean = x; quiet(fys,js,a,f,t) }), sf, st))
  out$elasticity = out$value/l0*out$sensitivity
  if(ftab) out[out$parameter=="f",c("value","sensitivity")] = NA
  out
}
