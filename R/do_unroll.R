#' Construct an age-based MPM by unrolling stage durations
#'
#' Converts life-history parameters into a full age-based (Leslie-type)
#' matrix by "unrolling" each juvenile stage into its constituent annual age
#' classes. Supports fixed or variable stage durations, optional
#' within-stage survival ramps, and adult senescence with a maximum age. This
#' is generally the recommended method for modeling any age-structured
#' population.
#'
#' @inheritParams init_input_check
#'
#' @details
#' **Pre-breeding census model.** The census occurs just before the breeding
#' event, so the youngest class is age 1 and the fertility entries of the
#' first row are `f * fys` (fecundity times first-year survival) for adults.
#' Survival from each age to the next is on the subdiagonal.
#'
#' **Matrix dimension.** Without senescence the matrix has
#' `sum(stage durations) + 1` classes: one per juvenile age, plus a single
#' adult class with a self-loop equal to adult survival. When `as` specifies
#' senescence the matrix has `max_age` classes, adults are followed by age,
#' and the last class has no survival.
#'
#' **Stage durations.** Each juvenile stage has a probability distribution of
#' durations, and these are convolved across stages to give the fraction of
#' each age class in each stage. A fixed integer duration is a single value.
#' A fixed non-integer duration is split between the two neighbouring
#' integers so that the mean is matched. When `t` has columns `dur`, `min`
#' and `max`, the distribution is the maximum-entropy distribution returned
#' by [vari_dur()], with the standard deviation taken from a fourth column
#' `sd` if there is one. A distribution can also be given directly, as a data
#' frame with columns `dur` and `prob`; see the examples. With variable
#' durations the matrix dimension is `sum(maximum durations) + 1`.
#'
#' **Survival ramp.** When `js` has a `min` column, annual survival within
#' each stage follows a monotonically increasing or decreasing curve
#' (computed by [ramp_fun()]) that matches the specified mean. It starts at
#' the specified minimum, or, if `min = NA`, from the mean survival of the
#' previous stage (first-year survival for the first stage), and heads toward
#' the mean survival of the next stage. The ramp of a stage covers the ages
#' from the end of the previous stage for the mean duration of the stage,
#' and the mean is matched over the whole ages in that span. Individuals that
#' enter the stage earlier or leave it later than that, which happens with
#' variable durations, keep the survival at the nearer end of the ramp.
#'
#' **Fecundity by age.** When `f` is a data frame with columns `age` and
#' `fec`, an adult of a listed age has the listed fecundity. Between listed
#' ages fecundity is interpolated linearly, and outside them it stays at the
#' first or last value, so two rows describe a linear rise from one level to
#' another. Individuals that are still juvenile at a given age do not
#' reproduce, whatever the table says. Without a maximum age the matrix is
#' extended to the last listed age, and the final class holds all older
#' adults.
#'
#' **Senescence.** When `as` has columns `old_age` and `max_age`, adults are
#' unrolled by age, survival declines linearly from `mean` at `old_age` to 0
#' at `max_age`, and no individual survives beyond `max_age`. Setting
#' `old_age` equal to `max_age` gives constant adult survival with a hard
#' maximum age.
#'
#' @return A square numeric age-based matrix of dimension
#'   `(total ages) x (total ages)`. The dominant eigenvalue equals lambda;
#'   [lambda_mpm()] and [r0_mpm()] return lambda and lifetime replacement (R0)
#'   from this matrix without an eigen-decomposition.
#' @references
#' Kendall, B.E., Fujiwara, M., Diaz-Lopez, J., Schneider, S., Voigt, J. and Wiesner, S., 2019.
#' Persistent problems in the construction of matrix population models.
#' *Ecological modelling*, 406, pp.33-43.
#' @seealso [lambda_mpm()], [r0_mpm()], [do_aas()], [do_fas()], [ramp_fun()],
#'   [vari_dur()]
#'
#' @examples
#' # Fixed duration, no ramp
#' scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
#'                  fec=1.5, dur=9, ramp=FALSE)
#' mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
#' lambda_mpm(mat)
#' r0_mpm(mat)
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
#' lambda_mpm(mat7)
#'
#' # The same, with a wider spread of durations (standard deviation 2.5)
#' dur_sd <- data.frame(dur=9, min=6, max=13, sd=2.5)
#' lambda_mpm(do_unroll(scen7$fysurv, scen7$jsurv, scen7$asurv, scen7$fec, dur_sd))
#'
#' # Fecundity rising with age: 1 at age 10, 3 from age 25 onward
#' fec_tab <- data.frame(age=c(10, 25), fec=c(1, 3))
#' mat_f <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, fec_tab, scen$dur)
#' dim(mat_f)
#' lambda_mpm(mat_f)
#'
#' # A duration distribution given directly: one table per juvenile stage
#' dur_tab <- list(data.frame(dur=7:10, prob=c(0.1, 0.4, 0.3, 0.2)))
#' lambda_mpm(do_unroll(scen7$fysurv, scen7$jsurv, scen7$asurv, scen7$fec, dur_tab))
#'
#' @export
do_unroll <- function(fys,js,as,f,t){
  init_input_check(fys,js,as,f,t)
  v = unroll_ages(fys,js,as,f,t)
  unname(rate_matrix(rates_age(v$surv,v$mature,v$fec,fys,v$loop,check=FALSE)))
}

#' Rates by age from stage inputs
#'
#' Internal helper for [do_unroll()]. Turns survival by stage, stage
#' durations, ramps, senescence and fecundity into three vectors over whole
#' ages, for [rates_age()].
#'
#' @inheritParams init_input_check
#'
#' @return A list with `surv`, `mature` and `fec` (one value per age) and
#'   `loop` (`TRUE` when there is no maximum age).
#'
#' @keywords internal
unroll_ages <- function(fys,js,as,f,t){
  d = dur_dist(t)    # distribution of the duration of each juvenile stage
  ns = length(d$pmf)    # number of juvenile stages
  nj = sum(sapply(d$pmf, function(x) max(x$dur)))    # oldest possible juvenile age
  sen = ncol(as)>1
  ftab = is.data.frame(f)    # fecundity by age
  na = if(sen) as$max_age else max(nj+1, if(ftab) f$age)    # number of age classes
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
      start = sum(d$mean[seq_len(s-1)])+1    # stage spans start <= age < start + mean duration
      r = ramp_ages(js$mean[s], if(nomin) ss[s] else js$min[s], ss[s+2], start, d$mean[s], nomin, ages)
      if(!is.null(r)) S[,s] = r
    }
  }
  P = stage_shares(d$pmf,na)

  sv = rowSums(S*P)    # survival by age
  if(!sen) sv[na] = as$mean
  if(ftab) f = if(nrow(f)>1) stats::approx(f$age,f$fec,ages,rule=2)$y else f$fec
  list(surv=sv, mature=P[,ns+1], fec=rep_len(f,na), loop=!sen)
}

#' Survival by age along a ramp
#'
#' Internal helper. The ramp of a stage covers the whole ages
#' `start <= age < start + md`; earlier and later ages take its end values.
#'
#' @param sm,sa,sz Mean survival over the ramp, survival at its start, and
#'   the survival it heads toward.
#' @param start,md First age of the stage and its mean duration.
#' @param nomin Logical. The ramp starts from the previous stage's survival.
#' @param ages The ages to evaluate.
#'
#' @return Survival at each of `ages`, or `NULL` if the ramp covers none.
#'
#' @keywords internal
ramp_ages <- function(sm,sa,sz,start,md,nomin,ages){
  these = ages[ages>start-1e-9 & ages<start+md-1e-9]
  if(!length(these)) return(NULL)
  r = ramp_at(sm,sa,sz,these-start+nomin,md+nomin)
  out = numeric(length(ages))
  out[these] = r
  out[ages<min(these)] = r[1]
  out[ages>max(these)] = r[length(r)]
  out
}

#' Share of each age in each stage
#'
#' Internal helper. Convolves the duration distributions of the juvenile
#' stages to give the fraction of each age class in each stage.
#'
#' @param pmf List of duration distributions, one per juvenile stage, each
#'   with `dur` and `prob`.
#' @param na Number of age classes.
#'
#' @return Matrix with one row per age and one column per stage (juvenile
#'   stages, then adult).
#'
#' @keywords internal
stage_shares <- function(pmf,na){
  ns = length(pmf)
  P = matrix(0,na,ns+1)    # fraction in each stage (cols) by age (rows)
  ent = c(1,rep(0,na-1))    # P(enter this stage at age x)
  inst = rep(1,na)    # P(in this stage or a later one at age x)
  for(s in 1:ns){
    td = pmf[[s]]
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
  P
}
