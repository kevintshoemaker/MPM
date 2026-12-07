#' Compute stage transition probabilities using the
#' “asymptotic age-within-stage structure” (AAS) method of
#' Kendall et al. (2019)
#'
#' Internal helper. Computes `gamma` (the fraction of survivors that
#' transition out of a stage) using the 'AAS' method of Kendall et al. (2019).
#'
#' @param s Numeric scalar. Survival rate for the focal stage.
#' @param l Numeric scalar. Current estimate of the population growth rate
#'   (lambda).
#' @param t Numeric scalar. Duration of the focal stage (years).
#'
#' @return Numeric scalar. The fraction of survivors that transition to the
#'   next stage.
#'
#' @references
#' Kendall, B.E., Fujiwara, M., Diaz-Lopez, J., Schneider, S., Voigt, J. and Wiesner, S., 2019.
#' Persistent problems in the construction of matrix population models.
#' *Ecological modelling*, 406, pp.33-43.
#'
#' @keywords internal

gamma_aas <- function(s,l,t){
  # gamma = r^(t-1) (1-r) / (1-r^t),  r = s/lambda;  limit as r -> 1 is 1/t
  sl = s/l
  if(isTRUE(all.equal(sl,1))) 1/t else (sl^(t-1)*(1-sl)) / (1-sl^t)
}

#' Exact lambda for the AAS model
#'
#' Internal helper. Solves the Euler-Lotka equation
#' `lambda^N (lambda - a) = F prod(s_g^t_g)`, with `N = sum(t_g)`, by Newton's
#' method started at or above the root.
#'
#' @param ss Numeric vector. Survival of each juvenile stage.
#' @param a Numeric scalar. Adult survival.
#' @param F Numeric scalar. Fertility (`f * fys`).
#' @param tt Numeric vector. Duration of each juvenile stage (years).
#' @param tol Numeric scalar. Convergence tolerance on the Newton step.
#' @param maxit Integer. Maximum number of Newton steps.
#'
#' @return Numeric scalar. The asymptotic population growth rate lambda.
#'
#' @keywords internal

lambda_aas <- function(ss,a,F,tt,tol=1e-13,maxit=100){
  # lambda solves  lambda^N (lambda - a) = F prod(s_g^t_g),  N = sum(t_g)
  N = sum(tt)
  rhs = F * prod(ss^tt)
  if(rhs==0) return(a)
  lam = a + rhs^(1/(N+1))   # start at or above the root
  for(i in 1:maxit){
    step = (lam^N*(lam-a) - rhs) / ((N+1)*lam^N - a*N*lam^(N-1))
    lam = lam - step
    if(abs(step) < tol) break
  }
  lam
}

#' Stage transition sub-diagonal entries (AAS method)
#'
#' @param s Numeric scalar. Survival of the focal stage.
#' @param l Numeric scalar. Current lambda estimate.
#' @param t Numeric scalar. Duration of the focal stage.
#'
#' @return Numeric vector of length 2: `c(stay, transition)` probabilities
#'   (both multiplied by `s`).
#'
#' @keywords internal
thistrans_aas <- function(s,l,t){
  gam = gamma_aas(s,l,t)   # compute gamma (fraction of survivors transitioning)
  c(s*(1-gam),s*gam)    # allocate the transitions
}

#' Construct a stage-based MPM using the “asymptotic age-within-stage structure” (AAS) method of
#' Kendall et al. (2019)
#'
#' Builds a stage-structured population matrix using the “asymptotic age-within-stage structure” (AAS) method of
#' Kendall et al. (2019). Lambda is obtained exactly, as the root of the
#' Euler-Lotka equation `lambda^N (lambda - a) = f fys prod(s_g^t_g)`, where
#' `s_g` and `t_g` are the survival and duration of juvenile stage `g`,
#' `N = sum(t_g)` and `a` is adult survival; the matrix is then built once.
#' The method assumes constant survival within each stage, exact (fixed)
#' stage durations and no senescence; a warning is issued if variable
#' durations, a survival ramp, or `old_age` and `max_age` are supplied.
#'
#' @inheritParams init_input_check
#'
#' @return A square numeric matrix of dimension `(number of stages) x
#'   (number of stages)`. The dominant eigenvalue of this matrix equals the
#'   asymptotic population growth rate lambda.
#'
#' @references
#' Kendall, B.E., Fujiwara, M., Diaz-Lopez, J., Schneider, S., Voigt, J. and Wiesner, S., 2019.
#' Persistent problems in the construction of matrix population models.
#' *Ecological modelling*, 406, pp.33-43.
#'
#' @seealso [do_unroll()], [do_fas()]
#'
#' @examples
#' scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96, fec=1.5,
#'                  dur=9, ramp=FALSE)
#' mat <- do_aas(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
#' popbio::lambda(mat)
#'
#' @export
do_aas <- function(fys,js,as,f,t){
  init_input_check(fys,js,as,f,t)
  ss = c(js[[1]],as$mean)   # join juv and adult survival rates
  n=length(ss); m0 <- matrix(0,n,n) ; m0[n,n] <- ss[n] ;  m0[1,n] <- f*fys    # construct init matrix
  l = lambda_aas(ss[-n],ss[n],f*fys,t[[1]])
  for(g in 1:(n-1)) m0[g:(g+1),g] = thistrans_aas(ss[g],l,t[[1]][g])
  if(ncol(t)>1) warning("this method is only valid for exact stage durations: variable stage durations not supported. Only first column of input 't' was used in this analysis")
  if(ncol(js)>1) warning("this method is only valid for constant survival within stage: survival 'ramp' not supported. Only first column of input 'js' was used in this analysis")
  if(ncol(as)>1) warning("this method does not support senescence or a maximum age. Only first column of input 'as' was used in this analysis")
  m0
}

#' Iterative AAS solver (superseded)
#'
#' Internal. The original fixed-point loop behind [do_aas()], kept for tests
#' only. Stops at a change in lambda of `tol` or after `maxit` passes, with a
#' warning if it has not converged.
#'
#' @inheritParams init_input_check
#' @param tol Numeric scalar. Convergence tolerance on lambda.
#' @param maxit Integer. Maximum number of passes.
#'
#' @return A square numeric stage-based matrix.
#'
#' @keywords internal
do_aas_iter <- function(fys,js,as,f,t,tol=1e-6,maxit=1000){
  init_input_check(fys,js,as,f,t)
  ss = c(js[[1]],as$mean)
  n=length(ss); m0 <- matrix(0,n,n) ; m0[n,n] <- ss[n] ;  m0[1,n] <- f*fys
  dif=Inf ; i=0
  while(dif>tol && i<maxit){
    l = popbio::lambda(m0)
    for(g in 1:(n-1)) m0[g:(g+1),g] = thistrans_aas(ss[g],l,t[[1]][g])
    dif = abs(popbio::lambda(m0) - l)
    i = i+1
  }
  if(dif>tol) warning("do_aas_iter() did not converge in ", maxit, " iterations")
  m0
}

