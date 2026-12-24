# Vectorised unrolled builder ---------------------------------

#' Rate table for many age-based (unrolled) models
#'
#' The many-rate-set form of [do_unroll()]: one row of vital rates in, one
#' rate set of a [rate_table()] out, with one class per year of age. Each row
#' gives the same model as [do_unroll()].
#'
#' @details
#' Optional columns switch on the further features of [do_unroll()]:
#'
#' * `js1_min`, `js2_min`, ...: a survival ramp within each juvenile stage,
#'   starting at this value. If any of these columns is present every stage
#'   has a ramp in every row, and `NA` (or a missing column) means the ramp
#'   starts from the survival of the previous stage.
#' * `dur1_min` and `dur1_max`, `dur2_min` and `dur2_max`, ...: variable
#'   stage durations, needed for every stage if used at all. `dur1_sd`,
#'   `dur2_sd`, ... give the standard deviation (`NA` for the default).
#' * `old_age` and `max_age`: senescence and a maximum age, as in the `as`
#'   argument of [do_unroll()]. If present they apply to every row.
#'
#' **One size for all rate sets.** The table has as many age classes as the
#' longest-lived row needs. Without a maximum age, rows with a shorter
#' juvenile period have extra adult age classes, which changes nothing in
#' the model: the last class still holds all older adults. With a maximum
#' age, classes beyond a row's own maximum age are empty.
#'
#' **Fecundity by age.** `fec_age` gives the shape of fecundity with age,
#' shared by all rate sets, and each row's `f` multiplies it. A row therefore
#' equals [do_unroll()] with the fecundity table `fec_age$fec * f`.
#'
#' Rows that ask for a spread of stage durations that cannot be attained are
#' reported in a single warning; see [vari_dur()].
#'
#' @param x Data frame with one row per rate set and columns `fys`
#'   (first-year survival), `js1`, `js2`, ... (mean survival of each juvenile
#'   stage), `as` (adult survival), `f` (fecundity) and `dur1`, `dur2`, ...
#'   (mean duration of each juvenile stage, in years), with the optional
#'   columns described below.
#' @param fec_age Optional data frame with columns `age` and `fec`: relative
#'   fecundity by age, interpolated as in [do_unroll()].
#'
#' @return A rate table (see [rate_table()]) with classes `age1`, `age2`,
#'   ....
#'
#' @seealso [do_unroll()], [rates_aas()], [rate_table()], [rate_matrix()]
#'
#' @examples
#' # Three populations that differ in juvenile survival and age at maturity
#' x <- data.frame(fys = 0.45, js1 = c(0.70, 0.75, 0.80), as = 0.96, f = 1.5,
#'                 dur1 = c(10, 9, 8))
#' rt <- rates_unroll(x)
#' rt
#' lambda_mpm(rate_matrix(rt, 2))
#' lambda_mpm(do_unroll(0.45, data.frame(mean = 0.75), data.frame(mean = 0.96),
#'                      1.5, data.frame(dur = 9)))
#'
#' # Variable age at maturity, a survival ramp and a maximum age of 60
#' x2 <- transform(x, js1_min = 0.5, dur1_min = dur1 - 3, dur1_max = dur1 + 4,
#'                 old_age = 60, max_age = 60)
#' dim(rate_matrix(rates_unroll(x2)))
#'
#' @export
rates_unroll <- function(x,fec_age=NULL){
  v = rate_input(x,"x")
  n = nrow(v$js); k = ncol(v$js); nm = names(x)
  opt = function(base,suf){   # optional columns, one per stage; NA where absent
    cols = paste0(base,"_",suf); m = matrix(NA_real_,n,k)
    for(g in which(cols%in%nm)){
      if(!is.numeric(x[[cols[g]]])) stop("'x': column ",cols[g]," must be numeric")
      m[,g] = x[[cols[g]]]
    }
    list(m=m,has=cols%in%nm)
  }
  row1 = function(bad) which(bad,arr.ind=TRUE)[1]
  jmin = opt(colnames(v$js),"min")
  dlo = opt(colnames(v$dur),"min"); dhi = opt(colnames(v$dur),"max"); dsd = opt(colnames(v$dur),"sd")
  ramp = any(jmin$has); vard = any(dlo$has|dhi$has|dsd$has)
  if(ramp && any(jmin$m<0 | jmin$m>1,na.rm=TRUE)) stop("'x': the start of a survival ramp must be between 0 and 1 (row ",row1(jmin$m<0 | jmin$m>1),")")
  if(vard){
    if(!all(dlo$has&dhi$has)) stop("'x': variable durations need a minimum and a maximum column (dur1_min, dur1_max, ...) for every juvenile stage")
    bad = is.na(dlo$m) | is.na(dhi$m) | dlo$m>v$dur | v$dur>dhi$m
    if(any(bad)) stop("'x': mean stage duration must lie between the minimum and maximum duration (row ",row1(bad),")")
    if(any(dsd$m<0,na.rm=TRUE)) stop("'x': the standard deviation of a stage duration must not be negative (NA for the default)")
  }
  sen = any(c("old_age","max_age")%in%nm)
  if(sen){
    if(!all(c("old_age","max_age")%in%nm)) stop("'x': 'old_age' and 'max_age' go together")
    old = x$old_age; mx = x$max_age
    bad = is.na(old) | is.na(mx) | old%%1!=0 | mx%%1!=0 | old>mx
    if(!is.numeric(old) || !is.numeric(mx) || any(bad)) stop("'x': 'old_age' and 'max_age' must be whole numbers with old_age <= max_age (row ",row1(bad),")")
    bad = mx<=rowSums(ceiling(if(vard) dhi$m else v$dur))
    if(any(bad)) stop("'x': 'max_age' must be greater than the total duration of the juvenile stages (row ",row1(bad),")")
  }
  if(!is.null(fec_age)){
    fa = fec_age
    if(!is.data.frame(fa) || !all(c("age","fec")%in%names(fa)) || !is.numeric(fa$age) || !is.numeric(fa$fec) || !nrow(fa) || anyNA(fa$age) || anyNA(fa$fec))
      stop("'fec_age' must be a data frame with numeric columns 'age' and 'fec'")
    if(any(fa$age<1 | fa$age%%1!=0) || anyDuplicated(fa$age) || any(fa$fec<0))
      stop("'fec_age' needs distinct whole ages of at least 1 and fecundity that is not negative")
  }

  # rows that share a duration distribution share the stage shares P
  hex = function(m) do.call(paste,lapply(seq_len(ncol(m)),function(j) sprintf("%a",m[,j])))
  key = hex(if(vard) cbind(v$dur,dlo$m,dhi$m,dsd$m) else v$dur)
  first = which(!duplicated(key)); grp = match(key,key[first])
  wmsg = character(0); wgrp = integer(0)
  op = options(MPM.warn_once=FALSE); on.exit(options(op))
  dists = lapply(seq_along(first),function(u){
    i = first[u]; t = data.frame(dur=v$dur[i,])
    if(vard){ t$min = dlo$m[i,]; t$max = dhi$m[i,]; t$sd = dsd$m[i,] }
    withCallingHandlers(dur_dist(t),warning=function(w){
      wmsg <<- c(wmsg,conditionMessage(w)); wgrp <<- c(wgrp,u); invokeRestart("muffleWarning") })
  })
  if(length(wgrp)) warning(sum(grp%in%wgrp)," rate set(s) ask for a spread of stage durations that cannot be attained. First is row ",
                           first[wgrp[1]],": ",wmsg[1],call.=FALSE)
  nj = sapply(dists,function(d) sum(sapply(d$pmf,function(p) max(p$dur))))    # oldest possible juvenile age
  A = if(sen) max(mx) else max(nj+1,fec_age$age)
  ages = 1:A

  sv = mat = matrix(0,n,A)
  for(u in seq_along(first)){
    idx = which(grp==u); m = length(idx); d = dists[[u]]
    P = stage_shares(d$pmf,A)
    s_u = matrix(0,m,A)
    for(s in 1:k){
      Ss = matrix(v$js[idx,s],m,A)
      if(ramp){
        prev = if(s==1) v$fys[idx] else v$js[idx,s-1]
        nxt = if(s==k) v$as[idx] else v$js[idx,s+1]
        nomin = is.na(jmin$m[idx,s])
        sa = ifelse(nomin,prev,jmin$m[idx,s])
        start = sum(d$mean[seq_len(s-1)])+1
        rk = hex(cbind(v$js[idx,s],sa,nxt,nomin))
        for(j in which(!duplicated(rk))){
          r = ramp_ages(v$js[idx[j],s],sa[j],nxt[j],start,d$mean[s],nomin[j],ages)
          if(!is.null(r)) Ss[rk==rk[j],] = rep(r,each=sum(rk==rk[j]))
        }
      }
      s_u = s_u + Ss*rep(P[,s],each=m)
    }
    Sa = matrix(v$as[idx],m,A)
    if(sen){
      ag = matrix(ages,m,A,byrow=TRUE); o = matrix(old[idx],m,A); M = matrix(mx[idx],m,A)
      w = ag>=o & M>o
      Sa[w] = Sa[w]*((M-ag)/(M-o))[w]    # linear decline from old_age to 0 at max_age
    }
    s_u = s_u + Sa*rep(P[,k+1],each=m)
    if(!sen) s_u[,max(nj[u]+1,fec_age$age):A] = v$as[idx]
    sv[idx,] = s_u
    mat[idx,] = rep(P[,k+1],each=m)
  }
  if(sen){
    ag = matrix(ages,n,A,byrow=TRUE)
    sv[ag>=mx] = 0; mat[ag>mx] = 0    # nothing beyond a row's own maximum age
  }
  rel = if(is.null(fec_age)) rep(1,A) else if(nrow(fec_age)>1) stats::approx(fec_age$age,fec_age$fec,ages,rule=2)$y else rep(fec_age$fec,A)
  rates_age(sv,mat,outer(v$f,rel),v$fys,loop=!sen)
}
