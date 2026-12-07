#' Construct an age-based MPM by unrolling stage durations
#'
#' Converts life-history parameters into a full age-based (Leslie-type)
#' matrix by "unrolling" each juvenile stage into its constituent annual age
#' classes. Supports fixed or variable stage durations and optional
#' within-stage survival ramps. This is generally the recommended method for
#' modeling any age-structured population.
#'
#' @inheritParams init_input_check
#'
#' @details
#' **Pre-breeding census model.** All fertility terms implicitly assume that
#' the census occurs just before the breeding event, so the fertility
#' row of the matrix is `f * fys` (fecundity × first-year survival). The
#' matrix dimension equals `sum(stage durations) + 1` (the `+1` is for the
#' adult stage), or `max_age` when `as` specifies senescence.
#'
#' **Variable stage durations.** When `t` has three columns (`dur`, `min`,
#' `max`), the probability distribution of ages at stage transition is
#' computed via maximum-entropy optimization ([vari_dur()]) and convolved
#' across stages.
#'
#' **Survival ramp.** When `js` has a `min` column, annual survival within
#' each stage follows a monotonically increasing or decreasing curve
#' (computed by [ramp_fun()]) that starts at the specified minimum (or the
#' previous stage's maximum if `min = NA`) and ends at the minimum survival
#' of the subsequent stage, while matching the specified mean.
#'
#' @return A square numeric age-based matrix of dimension
#'   `(total ages) x (total ages)`. The dominant eigenvalue equals lambda.
#' @references
#' Kendall, B.E., Fujiwara, M., Diaz-Lopez, J., Schneider, S., Voigt, J. and Wiesner, S., 2019.
#' Persistent problems in the construction of matrix population models.
#' *Ecological modelling*, 406, pp.33-43.
#' @seealso [do_aas()], [do_fas()], [ramp_fun()], [vari_dur()]
#'
#' @examples
#' # Fixed duration, no ramp
#' scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
#'                  fec=1.5, dur=9, ramp=FALSE)
#' mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
#' popbio::lambda(mat)
#'
#' # Variable stage duration with survival ramp
#' scen7 <- gen_scen(
#'   fysurv = 0.45,
#'   jsurv  = data.frame(mean = 0.75, min = 0.5),
#'   asurv  = 0.95,
#'   fec    = 2.29,
#'   dur    = data.frame(dur=9, min=6, max=13),
#'   ramp   = TRUE
#' )
#' mat7 <- do_unroll(scen7$fysurv, scen7$jsurv, scen7$asurv,
#'                   scen7$fec, scen7$dur)
#' popbio::lambda(mat7)
#'
#' @export
do_unroll <- function(fys,js,as,f,t){
  init_input_check(fys,js,as,f,t)
  if(ncol(t)==1 && any(t$dur%%1!=0)){     # accommodate non-integer stage durations...
    t = data.frame(dur=t$dur,min=floor(t$dur),max=ceiling(t$dur))
  }
  ns = nrow(t)    # number of juvenile stages
  nj = sum(t[[ncol(t)]])    # oldest possible juvenile age
  sen = ncol(as)>1
  na = if(sen) as$max_age else nj+1    # number of age classes
  ages = 1:na

  S = matrix(c(js$mean,as$mean),na,ns+1,byrow=TRUE)    # survival by age (rows) within each stage (cols)
  if(sen){
    old = as$old_age:as$max_age
    S[old,ns+1] = seq(as$mean,0,length=length(old))
  }
  if(ncol(js)>1){  # if survival ramp
    ss = c(fys,js$mean,as$mean)
    for(s in 1:ns){
      nomin = is.na(js$min[s])    # ramp starts at the previous stage's survival
      start = sum(t$dur[seq_len(s-1)])+1
      these = start:(start+t$dur[s]-1)
      r = ramp_fun(js$mean[s], if(nomin) ss[s] else js$min[s], ss[s+2],
                   t$dur[s]+if(nomin) 2 else 1, include_first=!nomin)
      S[ages%in%these,s] = r
      S[ages<min(these),s] = r[1]
      S[ages>max(these),s] = r[length(r)]
    }
  }

  P = matrix(0,na,ns+1)    # fraction in each stage (cols) by age (rows)
  if(ncol(t)>1){   # if variable stage durations
    ent = c(1,rep(0,na-1))    # P(enter this stage at age x)
    inst = rep(1,na)    # P(in this stage or a later one at age x)
    for(s in 1:ns){
      td = vari_dur(t[s,1],t[s,2],t[s,3])
      nxt = rep(0,na)
      for(a in which(ent>1e-15)){   # convolve entry age with stage duration
        x = a+td$dur; ok = x<=na
        nxt[x[ok]] = nxt[x[ok]] + ent[a]*td$prob[ok]
      }
      ent = nxt
      stay = pmax(0,pmin(1,1-cumsum(ent)))    # P(not yet in the next stage)
      P[,s] = inst*stay
      inst = inst*(1-stay)
    }
    P[,ns+1] = inst
  }else{
    P[cbind(ages,findInterval(ages,c(1,cumsum(t$dur)+1)))] = 1
  }

  m0 <- matrix(0,na,na)
  m0[cbind(2:na,1:(na-1))] = rowSums(S*P)[-na]    # survival by age
  m0[1,] = P[,ns+1]*f*fys
  if(!sen) m0[na,na] <- as$mean
  m0
}
