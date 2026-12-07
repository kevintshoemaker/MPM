# Stage duration distributions ---------------------------------

#' Exponential tilting to match moments
#'
#' Internal helper. Finds the distribution `p proportional to exp(X theta)`
#' on a finite support whose expectations `E[X]` equal `target`, by damped
#' Newton steps on the convex dual `log sum exp(X theta) - theta . target`.
#' This is the maximum-entropy distribution subject to those moment
#' constraints.
#'
#' @param X Numeric matrix. One row per support point, one column per
#'   constrained statistic.
#' @param target Numeric vector. Required expectation of each column of `X`.
#' @param th Numeric vector. Starting value of `theta`.
#' @param tol Numeric scalar. Convergence tolerance on the Newton step.
#' @param maxit Integer. Maximum number of Newton steps.
#'
#' @return A list with `p` (the probabilities), `th` (the fitted `theta`) and
#'   `conv` (logical, whether the iteration converged).
#'
#' @keywords internal
tilt <- function(X,target,th,tol=1e-12,maxit=200){
  prob = function(th){ s = drop(X%*%th); p = exp(s-max(s)); p/sum(p) }
  dual = function(th){ s = drop(X%*%th); max(s) + log(sum(exp(s-max(s)))) - sum(th*target) }
  conv = FALSE
  for(i in 1:maxit){
    p = prob(th)
    mu = colSums(X*p)
    H = crossprod(X*p,X) - tcrossprod(mu)   # covariance of X under p
    step = tryCatch(solve(H,mu-target), error=function(e) NULL)
    if(is.null(step)) break
    k = 1; f0 = dual(th)
    while(dual(th-k*step) > f0 && k > 1e-8) k = k/2
    th = th - k*step
    if(max(abs(k*step)) < tol){ conv = TRUE; break }
  }
  list(p=prob(th), th=th, conv=conv)
}

#' Maximum-entropy distribution with a given mean and variance
#'
#' Internal helper. On the integer support `x`, the maximum-entropy
#' distribution with mean `m` and variance `v` is `p_x proportional to exp(a x + b x^2)`, a
#' discretised truncated normal, which is unimodal (log-concave) when
#' `b <= 0`. If `v` cannot be matched by a unimodal distribution with mean
#' `m`, the mean is kept and the nearest attainable spread is used, with a
#' warning.
#'
#' @param x Integer vector. Consecutive possible durations (at least three).
#' @param m Numeric scalar. Mean duration.
#' @param v Numeric scalar. Variance of duration.
#'
#' @return Numeric vector of probabilities, one per element of `x`.
#'
#' @keywords internal
maxent_dur <- function(x,m,v){
  n = length(x); z = x-m
  msg = function(got) warn_once("stage duration: a standard deviation of ", signif(sqrt(v),3), " is not attainable with mean ", m, " on ", x[1], "-", x[n], "; mean kept, standard deviation set to ", signif(got,3))
  if(m==x[1] || m==x[n]){   # only a point mass has its mean at the edge
    if(v>0) msg(0)
    return(as.numeric(x==m))
  }
  vmin = (m-floor(m))*(ceiling(m)-m)   # narrowest: the two integers around m
  if(v<=vmin){
    if(v<vmin) msg(sqrt(vmin))
    p = numeric(n)
    if(vmin==0) p[x==m] = 1 else { p[x==floor(m)] = ceiling(m)-m; p[x==ceiling(m)] = m-floor(m) }
    return(p)
  }
  g = tilt(cbind(z),0,0)   # widest unimodal: b = 0, p proportional to exp(a x)
  vg = sum(g$p*z^2)
  if(v>=vg){
    if(v>vg) msg(sqrt(vg))
    return(g$p)
  }
  s = tilt(cbind(z,z^2),c(0,v),c(0,-1/(2*v)))
  if(!s$conv) stop("could not find a stage duration distribution with mean ", m, " and standard deviation ", signif(sqrt(v),3), " on ", x[1], "-", x[n])
  s$p
}

#' Stage duration distribution as plain vectors
#'
#' Internal. The computation behind [vari_dur()], returning a list instead of
#' a data frame.
#'
#' @inheritParams vari_dur
#'
#' @return A list with `dur` (possible durations) and `prob` (their
#'   probabilities).
#'
#' @keywords internal
dur_pmf <- function(meand,mind,maxd,sdd=NULL){
  dur = floor(mind):ceiling(maxd)
  n = length(dur)
  if(meand<dur[1] || meand>dur[n]) stop("mean stage duration must lie between the minimum and maximum duration")
  if(is.null(sdd)) sdd = (dur[n]-dur[1])/5
  prob = if(n==1) 1 else if(n==2) c(dur[2]-meand,meand-dur[1]) else maxent_dur(dur,meand,sdd^2)
  list(dur=dur,prob=prob)
}

#' Warn once per session
#'
#' Internal. Issues a warning the first time a given message occurs in a
#' session and stays silent afterwards, so that a loop over many scenarios
#' is not flooded. Set `options(MPM.warn_once = FALSE)` to warn every time.
#'
#' @param ... Pieces of the message, pasted together.
#'
#' @return Invisibly `NULL`.
#'
#' @keywords internal
warn_once <- function(...){
  msg = paste0(...)
  if(!isFALSE(getOption("MPM.warn_once"))){
    if(exists(msg, envir=warned, inherits=FALSE)) return(invisible())
    assign(msg, TRUE, envir=warned)
    msg = paste0(msg, " (this warning is shown once per session)")
  }
  warning(msg, call.=FALSE)
}
warned <- new.env()

#' Mean duration of each juvenile stage
#'
#' Internal. Reads the mean stage durations from any of the accepted forms of
#' the `t` argument, and reports whether any stage has a variable duration.
#'
#' @inheritParams init_input_check
#'
#' @return A list with `mean` (numeric vector, one per stage) and `var`
#'   (logical).
#'
#' @keywords internal
dur_mean <- function(t){
  if(is.data.frame(t) && !"prob"%in%names(t)) return(list(mean=t[[1]], var=ncol(t)>1))
  if(is.data.frame(t)) t = list(t)
  isd = sapply(t,is.data.frame)
  list(mean=sapply(t, function(x) if(is.data.frame(x)) sum(x$dur*x$prob)/sum(x$prob) else x), var=any(isd))
}

#' Duration distribution of each juvenile stage
#'
#' Internal. Converts the `t` argument of the MPM functions into one duration
#' distribution per juvenile stage. A fixed integer duration is a point mass;
#' a fixed non-integer duration is split between the two neighbouring
#' integers; a variable duration given as mean, minimum and maximum uses
#' [vari_dur()]; a `dur`/`prob` table is used as it is.
#'
#' @inheritParams init_input_check
#'
#' @return A list with `mean` (mean duration of each stage) and `pmf` (a list
#'   with one element per stage, each a list with `dur` and `prob`).
#'
#' @keywords internal
dur_dist <- function(t){
  m = dur_mean(t)$mean
  if(is.data.frame(t) && !"prob"%in%names(t)){
    lo = if(ncol(t)>1) t[[2]] else floor(m)
    hi = if(ncol(t)>1) t[[3]] else ceiling(m)
    sdd = if(ncol(t)>3) t[[4]] else rep(NA,length(m))
    pmf = lapply(seq_along(m), function(s) dur_pmf(m[s],lo[s],hi[s],if(is.na(sdd[s])) NULL else sdd[s]))
  }else{
    if(is.data.frame(t)) t = list(t)
    pmf = lapply(t, function(x){
      if(!is.data.frame(x)) return(dur_pmf(x,floor(x),ceiling(x)))
      keep = x$prob>0
      list(dur=x$dur[keep], prob=x$prob[keep]/sum(x$prob))
    })
  }
  list(mean=m, pmf=pmf)
}

#' Compute maximum-entropy distribution for variable stage duration
#'
#' For a stage with a mean, minimum, and maximum duration, returns the
#' probability distribution over integer durations that maximizes entropy
#' subject to matching the mean and a standard deviation. That distribution
#' is `p_x proportional to exp(a x + b x^2)`, a discretised truncated normal, and `a` and
#' `b` are found exactly by Newton's method.
#'
#' @details
#' The standard deviation defaults to one fifth of the range of durations.
#' Not every combination of mean and standard deviation is attainable by a
#' unimodal distribution on the given range: for example, a mean equal to the
#' minimum is only possible if the duration is always the minimum. In such
#' cases the mean is kept, the closest attainable standard deviation is used,
#' and a warning is issued. Each such warning is shown once per session; set
#' `options(MPM.warn_once = FALSE)` to see it on every call.
#'
#' With only two possible durations the distribution is fixed by the mean,
#' and `sdd` is ignored.
#'
#' The result can be passed to [do_unroll()] as the duration of a stage, for
#' example `t = list(vari_dur(9, 5, 12, sdd = 2))`, and so can any other data
#' frame with columns `dur` and `prob`.
#'
#' @param meand Numeric. Mean stage duration (years).
#' @param mind Numeric. Minimum stage duration (years).
#' @param maxd Numeric. Maximum stage duration (years).
#' @param sdd Numeric. Standard deviation of stage duration (years). Defaults
#'   to one fifth of the range, `(ceiling(maxd) - floor(mind)) / 5`.
#'
#' @return A data frame with columns:
#'   \describe{
#'     \item{`dur`}{Integer stage durations considered.}
#'     \item{`prob`}{Probability of each duration.}
#'   }
#'
#' @examples
#' d <- vari_dur(meand=9, mind=5, maxd=12)
#' plot(d$dur, d$prob, type="h", xlab="Stage duration", ylab="Probability")
#'
#' # a wider distribution on the same range
#' d2 <- vari_dur(meand=9, mind=5, maxd=12, sdd=2)
#'
#' @export
vari_dur <- function(meand, mind, maxd, sdd=NULL){
  as.data.frame(dur_pmf(meand,mind,maxd,sdd))
}
