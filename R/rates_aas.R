# Vectorised AAS builder ---------------------------------

#' Read a table of vital rates
#'
#' Internal helper. Picks the vital rates out of a data frame with one row
#' per rate set and columns `fys`, `js1`, `js2`, ..., `as`, `f`, `dur1`,
#' `dur2`, ..., and checks them. Other columns are left alone.
#'
#' @param x Data frame of vital rates.
#' @param what Name of the argument, for messages.
#'
#' @return A list with `fys`, `as` and `f` (vectors), `js` and `dur`
#'   (matrices with one column per juvenile stage) and `extra` (names of
#'   optional columns present, such as `js1_min` or `max_age`).
#'
#' @keywords internal
rate_input <- function(x,what="x"){
  if(!is.data.frame(x) || !nrow(x)) stop("'",what,"' must be a data frame with one row per rate set")
  nm = names(x)
  pick = function(p){ v = grep(paste0("^",p,"[0-9]+$"),nm,value=TRUE); v[order(as.integer(sub(p,"",v)))] }
  js = pick("js"); du = pick("dur")
  miss = setdiff(c("fys","as","f"),nm)
  if(length(miss)) stop("'",what,"' lacks column(s): ",paste(miss,collapse=", "))
  if(!length(js) || !identical(sub("js","",js),sub("dur","",du)))
    stop("'",what,"' needs columns js1, js2, ... and a matching dur1, dur2, ...")
  out = list(fys=x$fys,as=x$as,f=x$f,js=as.matrix(x[js]),dur=as.matrix(x[du]),
             extra=grep("_(min|max|sd)$|^(old_age|max_age)$",nm,value=TRUE))
  for(k in c("fys","as","f","js","dur")){
    v = out[[k]]
    if(!is.numeric(v) || any(!is.finite(v))) stop("'",what,"': ",k," must be numeric with no missing values (row ",which(!is.finite(v),arr.ind=TRUE)[1],")")
    lim = if(k%in%c("fys","as","js")) v<0 | v>1 else if(k=="dur") v<=0 else v<0
    if(any(lim)) stop("'",what,"': ",k," out of range (row ",which(lim,arr.ind=TRUE)[1],")")
  }
  out
}

#' Exact lambda for many AAS models
#'
#' Internal helper. Solves `lambda^N (lambda - a) = F prod(s_g^t_g)` for every
#' rate set by the Newton steps of [lambda_aas()], stopping each rate set when
#' its own step falls below `tol`.
#'
#' @param js,dur Matrices: survival and duration of each juvenile stage, one
#'   row per rate set.
#' @param a,F Vectors: adult survival and fertility (`f * fys`).
#' @param tol,maxit As for [lambda_aas()].
#'
#' @return Numeric vector of growth rates.
#'
#' @keywords internal
lambda_aas_vec <- function(js,a,F,dur,tol=1e-13,maxit=100){
  N = rowSums(dur)
  rhs = F
  for(g in seq_len(ncol(js))) rhs = rhs*js[,g]^dur[,g]
  lam = a + rhs^(1/(N+1))    # start at or above the root; rhs = 0 gives lambda = a
  act = which(rhs>0)
  for(i in seq_len(maxit)){
    if(!length(act)) break
    l = lam[act]; Na = N[act]; aa = a[act]
    step = (l^Na*(l-aa) - rhs[act]) / ((Na+1)*l^Na - aa*Na*l^(Na-1))
    lam[act] = l - step
    act = act[abs(step)>=tol]
  }
  if(length(act)) warning("lambda did not converge for ",length(act)," rate set(s); first is row ",act[1])
  unname(lam)
}

#' Rate table for many stage-based (AAS) models
#'
#' The many-rate-set form of [do_aas()]: one row of vital
#' rates in, one rate set of a [rate_table()] out, with one class per juvenile
#' stage and one adult class. Each row gives the same matrix as [do_aas()].
#'
#' @details
#' The fraction of a stage's survivors that move on each year,
#' `gamma = x^(t-1) (1 - x) / (1 - x^t)` with `x = s / lambda`, describes the
#' age mix within the stage. That mix is set by the last few years, not by
#' this year's rates. So the fractions are computed from `ref`, the expected
#' rates, while survival and fecundity come from `x`, the rates of the year.
#' With `ref` left out the two are the same.
#'
#' Survival ramps, variable durations, senescence and a maximum age are not
#' part of the AAS method. Columns describing them are ignored with a warning.
#'
#' @param x Data frame with one row per rate set and columns `fys`
#'   (first-year survival), `js1`, `js2`, ... (survival of each juvenile
#'   stage), `as` (adult survival), `f` (fecundity) and `dur1`, `dur2`, ...
#'   (duration of each juvenile stage, in years).
#' @param ref Optional data frame of the same form, with one row or one row
#'   per rate set: the expected rates, from which the growth rate and the
#'   fractions moving on are found. Defaults to `x`.
#' @param tol,maxit Convergence tolerance and maximum number of Newton steps.
#'
#' @return A rate table (see [rate_table()]) with classes `juv1`, `juv2`,
#'   ..., `adult`. Its `lambda_ref` is the growth rate at `ref`.
#'
#' @references
#' Kendall, B.E., Fujiwara, M., Diaz-Lopez, J., Schneider, S., Voigt, J. and Wiesner, S., 2019.
#' Persistent problems in the construction of matrix population models.
#' *Ecological modelling*, 406, pp.33-43.
#'
#' @seealso [do_aas()], [rate_table()], [rate_matrix()]
#'
#' @examples
#' # Three populations that differ in juvenile survival and age at maturity
#' x <- data.frame(fys = 0.45, js1 = c(0.70, 0.75, 0.80), as = 0.96, f = 1.5,
#'                 dur1 = c(10, 9, 8))
#' rt <- rates_aas(x)
#' rt$lambda_ref
#' rate_matrix(rt, 2)
#' do_aas(0.45, data.frame(mean = 0.75), data.frame(mean = 0.96), 1.5,
#'        data.frame(dur = 9))
#'
#' # A poor year: survival and fecundity fall, the age mix within the
#' # juvenile stage does not
#' bad <- transform(x, js1 = js1 - 0.1, f = 1)
#' rate_matrix(rates_aas(bad, ref = x), 2)
#'
#' @export
rates_aas <- function(x,ref=NULL,tol=1e-13,maxit=100){
  v = rate_input(x,"x")
  r = if(is.null(ref)) v else rate_input(ref,"ref")
  n = nrow(v$js); k = ncol(v$js)
  if(ncol(r$js)!=k || !nrow(r$js)%in%c(1,n)) stop("'ref' needs the same stages as 'x', and one row or one per rate set")
  if(nrow(r$js)!=n) r = lapply(r[c("fys","as","f","js","dur")],function(z) if(is.matrix(z)) z[rep(1,n),,drop=FALSE] else rep(z,n))
  if(length(c(v$extra,r$extra))) warning("the AAS method uses mean survival and mean durations only; ignored: ",
                                         paste(unique(c(v$extra,r$extra)),collapse=", "))
  lam = lambda_aas_vec(r$js,r$as,r$f*r$fys,r$dur,tol,maxit)
  sl = r$js/lam
  gam = sl^(r$dur-1)*(1-sl)/(1-sl^r$dur)    # gamma = x^(t-1) (1-x) / (1-x^t),  x = s/lambda
  tie = !is.finite(gam) | abs(1-sl)<1.5e-8*abs(sl)
  gam[tie] = (1/r$dur)[tie]    # limit as x -> 1

  prob = array(0,c(n,k+1,2))
  prob[,1:k,1] = 1-gam; prob[,1:k,2] = gam; prob[,k+1,1] = 1
  rate_table(surv=unname(cbind(v$js,v$as)), to=cbind(1:(k+1),c(2:(k+1),NA)), prob=prob,
             frac_repro=c(rep(0,k),1), fec=cbind(matrix(0,n,k),v$f), fys=v$fys,
             classes=data.frame(name=c(paste0("juv",1:k),"adult"),stage=1:(k+1),stringsAsFactors=FALSE),
             lambda_ref=lam)
}
