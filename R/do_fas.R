#' Construct a stage-based MPM using the "Flat Age-Within-Stage" (FAS) method (not recommended)
#'
#' Implements the "Flat Age-Within-Stage" (FAS) approximation, in which exactly
#' `1/t` of the survivors of each juvenile stage are assumed to move to the
#' next stage each year, where `t` is the stage duration. This treats every
#' age within a stage as equally common, which is true only when juvenile
#' survival equals lambda. The method is included for comparison purposes
#' only, and the function warns on every call.
#'
#' @details
#' Only the mean survival and mean durations are used; a warning is issued
#' if a survival ramp, variable durations, or `old_age` and `max_age` are
#' supplied.
#'
#' @inheritParams init_input_check
#'
#' @return A square numeric matrix with one class per juvenile stage and one
#'   adult class, laid out as for [do_aas()].
#'
#' @section Warning:
#' When juvenile survival is below lambda, as in most growing or stable
#' populations of long-lived species, this method overestimates the
#' population growth rate, often substantially. It **should not be used** for
#' management or conservation applications. It is retained here for
#' benchmarking against legacy analyses (e.g., the Gopher Tortoise SSA model).
#' @references
#' Kendall, B.E., Fujiwara, M., Diaz-Lopez, J., Schneider, S., Voigt, J. and Wiesner, S., 2019.
#' Persistent problems in the construction of matrix population models.
#' *Ecological modelling*, 406, pp.33-43.
#'
#' @seealso [do_aas()], [do_unroll()]
#'
#' @examples
#' scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96, fec=1.5,
#'                  dur=9, ramp=FALSE)
#' mat <- do_fas(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
#' max(Re(eigen(mat)$values))   # lambda: 1.092, against 1.007 from do_aas()
#'
#' @export
do_fas <- function(fys,js,as,f,t){
  init_input_check(fys,js,as,f,t)
  if(is.data.frame(f)) stop("fecundity by age is only supported by do_unroll()")
  ss = c(js[[1]],as$mean)
  n=length(ss); m0 <- matrix(0,n,n) ; m0[n,n] <- ss[n] ;  m0[1,n] <- f*fys    # construct init matrix
  d = dur_mean(t)
  gam <- 1/d$mean    # fraction of stage that is in the transition age
  for(g in 1:(n-1)) m0[g:(g+1),g] <- c(ss[g]*(1-gam[g]), ss[g]*gam[g] )
  warning("this method is incorrect in most cases and can be highly misleading in many real-world species")
  if(d$var) warning("variable stage durations not supported. Only the mean durations in input 't' were used in this analysis")
  if(ncol(js)>1) warning("this method is only valid for constant survival within stage: survival 'ramp' not supported. Only first column of input 'js' was used in this analysis")
  if(ncol(as)>1) warning("this method does not support senescence or a maximum age. Only first column of input 'as' was used in this analysis; use do_unroll() for senescence or a maximum age")
  m0
}
