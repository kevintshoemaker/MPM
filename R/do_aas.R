# AAS method ---------------------------------

#' AAS transition fraction
#'
#' Internal helper. Computes `gamma`, the fraction of the survivors of a stage
#' that move on to the next stage each year, under the asymptotic
#' age-within-stage (AAS) method of Kendall et al. (2019):
#' `gamma = x^(t-1) (1 - x) / (1 - x^t)`, where `x = s / lambda`. When
#' `x = 1` the limit `1/t` is returned.
#'
#' @param s Numeric scalar. Survival rate for the focal stage.
#' @param l Numeric scalar. Population growth rate (lambda).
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

#' Matrix entries for one juvenile stage (AAS method)
#'
#' Internal helper. Splits the survival of a stage into the probability of
#' surviving and staying in the stage and the probability of surviving and
#' moving to the next stage.
#'
#' @param s Numeric scalar. Survival of the focal stage.
#' @param l Numeric scalar. Population growth rate (lambda).
#' @param t Numeric scalar. Duration of the focal stage (years).
#'
#' @return Numeric vector of length 2: `c(stay, transition)`, equal to
#'   `c(s * (1 - gamma), s * gamma)`.
#'
#' @keywords internal
thistrans_aas <- function(s,l,t){
  gam = gamma_aas(s,l,t)   # compute gamma (fraction of survivors transitioning)
  c(s*(1-gam),s*gam)    # allocate the transitions
}

#' Construct a stage-based MPM using the asymptotic age-within-stage (AAS) method
#'
#' Builds a stage-structured population matrix, with one class per juvenile
#' stage and one adult class, using the "asymptotic age-within-stage
#' structure" (AAS) method of Kendall et al. (2019). The fraction of each
#' juvenile stage that moves on each year depends on lambda, so lambda is
#' found first, exactly, and the matrix is then built once.
#'
#' @details
#' Lambda is the root of the Euler-Lotka equation
#' `lambda^N (lambda - a) = f fys prod(s_g^t_g)`, where `s_g` and `t_g` are
#' the survival and duration of juvenile stage `g`, `N = sum(t_g)` and `a` is
#' adult survival. For fixed stage durations and constant survival within
#' stages this is the same lambda that [do_unroll()] gives.
#'
#' The method assumes constant survival within each stage, exact (fixed)
#' stage durations and no senescence. If `js` has a `min` column, `t`
#' describes variable durations, or `as` has `old_age` and `max_age`, only
#' the mean survival and mean durations are used and a warning is issued.
#'
#' @inheritParams init_input_check
#'
#' @return A square numeric matrix with one class per juvenile stage and one
#'   adult class. The column of a juvenile stage holds the probability of
#'   surviving and staying in the stage (on the diagonal) and of surviving
#'   and moving to the next stage (below the diagonal). The last column holds
#'   fertility `f * fys` in the first row and adult survival on the diagonal.
#'   The dominant eigenvalue of the matrix is lambda.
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
#' mat
#' max(Re(eigen(mat)$values))   # lambda
#'
#' @export
do_aas <- function(fys,js,as,f,t){
  init_input_check(fys,js,as,f,t)
  if(is.data.frame(f)) stop("fecundity by age is only supported by do_unroll()")
  ss = c(js[[1]],as$mean)   # join juv and adult survival rates
  n=length(ss); m0 <- matrix(0,n,n) ; m0[n,n] <- ss[n] ;  m0[1,n] <- f*fys    # construct init matrix
  d = dur_mean(t)
  l = lambda_aas(ss[-n],ss[n],f*fys,d$mean)
  for(g in 1:(n-1)) m0[g:(g+1),g] = thistrans_aas(ss[g],l,d$mean[g])
  if(d$var) warning("this method is only valid for exact stage durations: variable stage durations not supported. Only the mean durations in input 't' were used in this analysis")
  if(ncol(js)>1) warning("this method is only valid for constant survival within stage: survival 'ramp' not supported. Only first column of input 'js' was used in this analysis")
  if(ncol(as)>1) warning("this method does not support senescence or a maximum age. Only first column of input 'as' was used in this analysis; use do_unroll() for senescence or a maximum age")
  m0
}
