# Lambda and R0 for rate tables ---------------------------------

#' Stay and advance rates of a chain of classes
#'
#' Internal helper. A rate table is a chain when newborns enter class 1 and
#' the survivors of every class either stay or move to the next class. Tables
#' from [rates_unroll()] and [rates_aas()] are chains.
#'
#' @param x A rate table.
#'
#' @return `NULL` if `x` is not a chain. Otherwise a list of matrices with one
#'   row per rate set and one column per class: `P`, the probability of
#'   surviving and staying; `G`, of surviving and moving on; and `Fm`, the
#'   fertility of the class.
#'
#' @keywords internal
rate_chain <- function(x){
  n = nrow(x$surv); C = ncol(x$surv)
  d = x$to - seq_len(C)
  if(length(x$born_into)!=1 || x$born_into!=1 || any(!is.na(d) & d!=0 & d!=1)) return(NULL)
  P = G = matrix(0,n,C); sv = surv_mean(x)
  for(k in seq_len(ncol(x$to))){
    s = which(d[,k]==0); g = which(d[,k]==1)
    P[,s] = sv[,s]*x$prob[,s,k]; G[,g] = sv[,g]*x$prob[,g,k]
  }
  list(P=P, G=G, Fm=unname(x$frac_repro*x$fec*x$fys[,1]))
}

#' Growth rate of many chains of classes
#'
#' Internal helper. Solves
#' `sum_g F_g prod_{j<g} G_j / prod_{j<=g} (lambda - P_j) = 1` for every rate
#' set. With `p` the largest `P_j` that matters, the unknown is
#' `v = log(lambda - p)`, in which the logarithm of the left side is close to
#' a straight line both near `p` and far above it. Newton steps start at or
#' below the root and are kept inside a bracket around it, by bisection if
#' need be. Without self-loops (`p = 0`) these are the steps of
#' [lambda_mpm()]. Each rate set stops when its own step falls below `tol`.
#'
#' @param ch List from [rate_chain()].
#' @param tol,maxit Convergence tolerance and maximum number of Newton steps.
#'
#' @return Numeric vector of growth rates.
#'
#' @keywords internal
lambda_chain <- function(ch,tol=1e-13,maxit=100){
  P = ch$P; G = ch$G; Fm = ch$Fm; n = nrow(P); C = ncol(P)
  # gs: last class whose offspring count;  c_g = F_g prod_{j<g} G_j
  r = rep(TRUE,n); lg = pm = lam = pmx = lcs = numeric(n); gs = integer(n)
  for(g in 1:C){
    pm = pmax(pm,P[,g])
    w = which(r & Fm[,g]>0)
    lc = log(Fm[w,g]) + lg[w]
    gs[w] = g; pmx[w] = pm[w]; lcs[w] = lc
    lam[w] = pmax(lam[w],exp(lc/g))    # c_g lambda^(-g) = 1
    r = r & G[,g]>0; lg = lg + log(G[,g])
  }
  top = do.call(pmax,as.data.frame(P))
  off = col(P)>gs    # classes past the last one whose offspring count play no part
  P[off] = 0; Fm[off] = 0; G[off | col(P)==gs] = 0
  Q = pmx - P
  act = which(gs>0)
  # d = lambda - p.  Starts at or below the root: c_g lambda^(-g) >= 1, or c / (d (p+d)^(g-1)) >= 1
  v = rep(-Inf,n)
  v[act] = log(pmax(lam-pmx, exp(lcs-(gs-1)*log(pmx+exp(lcs/gs))), 4*.Machine$double.eps*pmx)[act])
  lo = v; hi = rep(Inf,n)
  for(i in seq_len(maxit)){
    if(!length(act)) break
    va = v[act]; d = exp(va); all = length(act)==n
    H = dH = D = 0; L = 1
    for(g in 1:max(gs[act])){
      inv = 1/(d + if(all) Q[,g] else Q[act,g])    # 1 / (lambda - P_g)
      D = D + d*inv
      tm = (if(all) Fm[,g] else Fm[act,g])*L*inv
      H = H + tm; dH = dH - tm*D    # d term / dv = -term * sum_{j<=g} d/(lambda-P_j)
      L = L*(if(all) G[,g] else G[act,g])*inv
    }
    left = H>=1
    lo[act[left]] = va[left]; hi[act[!left]] = va[!left]
    new = va - log(H)*H/dH
    a = lo[act]; b = hi[act]
    out = !(new>=a & new<=b)
    new[out] = ifelse(is.finite(b[out]),(a[out]+b[out])/2,va[out])
    if(i==1) new[!left] = va[!left]    # already at the root, to rounding
    v[act] = new
    act = act[abs(new-va)>=tol]
  }
  if(length(act)) warning("lambda did not converge for ",length(act)," rate set(s); first is row ",act[1])
  pmax(ifelse(gs>0,pmx+exp(v),0),top)
}

#' Lifetime replacement of many chains of classes
#'
#' Internal helper. `R0 = sum_g F_g prod_{j<g} G_j / prod_{j<=g} (1 - P_j)`.
#'
#' @param ch List from [rate_chain()].
#'
#' @return Numeric vector.
#'
#' @keywords internal
r0_chain <- function(ch){
  n = nrow(ch$P)
  R = numeric(n); L = rep(1,n)
  for(g in seq_len(ncol(ch$P))){
    inv = 1/(1-ch$P[,g])
    w = which(L>0 & ch$Fm[,g]>0)
    R[w] = R[w] + ch$Fm[w,g]*L[w]*inv[w]
    L = ifelse(ch$G[,g]>0,L*ch$G[,g]*inv,0)
  }
  R
}

#' Population growth rate of every rate set in a rate table
#'
#' Computes lambda, the asymptotic growth rate, for each rate set of a rate
#' table: the dominant eigenvalue of the matrix that [rate_matrix()] returns
#' for it.
#'
#' @details
#' Where the survivors of every class either stay or move to the next class,
#' and newborns enter the first class, lambda is the root of one equation and
#' all rate sets are solved together. That covers tables from
#' [rates_unroll()] and [rates_aas()], and is fast: a few seconds for several
#' hundred thousand rate sets. For a table from [rates_unroll()] the result
#' equals [lambda_mpm()] of each matrix.
#'
#' Any other table (classes that can be skipped or returned to, several
#' newborn classes) is solved one rate set at a time from the
#' eigen-decomposition of its matrix, which is slower.
#'
#' For a table from [rates_aas()] built with separate expected rates (`ref`),
#' the result is the growth rate of the rates of the year, not `lambda_ref`.
#'
#' @param x A rate table; see [rate_table()].
#' @param tol Numeric scalar. Convergence tolerance on the Newton step.
#' @param maxit Integer. Maximum number of Newton steps.
#'
#' @return Numeric vector with one growth rate per rate set.
#'
#' @seealso [r0_from_rates()], [lambda_mpm()], [rate_table()]
#'
#' @examples
#' # Three populations that differ in juvenile survival and age at maturity
#' x <- data.frame(fys = 0.45, js1 = c(0.70, 0.75, 0.80), as = 0.96, f = 1.5,
#'                 dur1 = c(10, 9, 8))
#' lambda_from_rates(rates_unroll(x))
#' lambda_from_rates(rates_aas(x))
#'
#' # the second population, one matrix at a time
#' lambda_mpm(mpm(0.45, 0.75, 0.96, 1.5, dur = 9))
#'
#' @export
lambda_from_rates <- function(x,tol=1e-13,maxit=100){
  if(!inherits(x,"mpm_rates")) stop("'x' must be a rate table")
  ch = rate_chain(x)
  if(!is.null(ch)) return(lambda_chain(ch,tol,maxit))
  vapply(seq_len(nrow(x$surv)),function(i) max(Re(eigen(rate_matrix(x,i),only.values=TRUE)$values)),0)
}

#' Lifetime replacement (R0) of every rate set in a rate table
#'
#' Computes the net reproductive rate for each rate set of a rate table: the
#' expected number of offspring surviving to their first census that a
#' newborn counted at its first census produces over the rest of its life.
#' `R0 < 1` exactly when lambda `< 1`.
#'
#' @details
#' With survival and transitions `U` and reproduction `F` (see
#' [rate_matrix()]), `R0` is the dominant eigenvalue of `F (I - U)^(-1)`. In a
#' rate table the offspring of every class are shared among the newborn
#' classes in the same way, so this is a single sum over classes and needs no
#' eigen-decomposition. For a table from [rates_unroll()] the result equals
#' [r0_mpm()] of each matrix.
#'
#' With several newborn classes (two sexes, for example) `R0` counts all
#' offspring, per newborn of the average kind.
#'
#' @param x A rate table; see [rate_table()].
#'
#' @return Numeric vector with one value per rate set. `Inf` where breeders
#'   never die; `NA`, with a warning, where it cannot be computed because a
#'   class is never left.
#'
#' @seealso [lambda_from_rates()], [r0_mpm()], [rate_table()]
#'
#' @examples
#' x <- data.frame(fys = 0.45, js1 = c(0.70, 0.75, 0.80), as = 0.96, f = 1.5,
#'                 dur1 = c(10, 9, 8))
#' r0_from_rates(rates_unroll(x))
#' r0_mpm(mpm(0.45, 0.75, 0.96, 1.5, dur = 9))
#'
#' @export
r0_from_rates <- function(x){
  if(!inherits(x,"mpm_rates")) stop("'x' must be a rate table")
  ch = rate_chain(x)
  if(!is.null(ch)) return(r0_chain(ch))
  C = ncol(x$surv); I = diag(C)
  # R0 = m' (I - U)^(-1) w,  F = w m'
  R = vapply(seq_len(nrow(x$surv)),function(i){
    w = numeric(C); w[x$born_into] = x$born_share[i,]*x$fys[i,]
    m = x$frac_repro[i,]*x$fec[i,]
    tryCatch(sum(m*solve(I-rate_matrix(x,i,parts=TRUE)$U,w)),error=function(e) NA_real_)
  },0)
  if(anyNA(R)) warning("R0 could not be computed for ",sum(is.na(R))," rate set(s) in which a class is never left; first is row ",which(is.na(R))[1])
  R
}
