# Life-history results from survivorship and fertility ---------------------------------

#' Discounted reproduction by age
#'
#' Internal helper. Returns `w_x = l_x m_x lambda^(-x)` for a matrix from
#' [do_unroll()], with the last term summed over the infinite tail of a
#' self-loop, and `q = a / lambda`, the yearly discount within that tail.
#'
#' @inheritParams lambda_mpm
#' @param lam Numeric scalar. Growth rate to discount by (1 for a cohort).
#'
#' @return A list with `w`, `q`, and the schedule `p` from `lxmx()`.
#'
#' @keywords internal
disc_repro <- function(mat,lam){
  p = lxmx(mat)
  n = length(p$c)
  w = p$c*lam^(-(1:n))
  q = if(p$a>0) p$a/lam else 0
  if(w[n]>0) w[n] = if(q<1) w[n]/(1-q) else Inf
  list(w=w, q=q, p=p)
}

#' Generation time of an unrolled matrix
#'
#' Computes the generation time for a matrix built by [do_unroll()] from its
#' survivorship and fertility schedule, without an eigen-decomposition.
#'
#' @details
#' With `l_x` the survival from age 1 to age `x` and `m_x` the fertility of
#' age `x`:
#'
#' * `type = "stable"`: the mean age of the mothers of the offspring produced
#'   in a population at its stable age distribution,
#'   `sum_x x l_x m_x lambda^(-x)`.
#' * `type = "cohort"`: the mean age at which a female produces her
#'   offspring, `sum_x x l_x m_x / R0`.
#'
#' The two are equal when lambda is 1. In a declining population the stable
#' value is the larger, because old mothers are relatively more common. A
#' self-loop in the last class (adults with no maximum age) is summed as an
#' infinite geometric tail. In a declining population with no maximum age,
#' lambda is only just above adult survival and the stable value can be very
#' large (hundreds of years); the cohort value, or a maximum age, is then
#' more informative.
#'
#' The matrices follow a pre-breeding census, so "offspring" are counted at
#' age 1 and a mother of age `x` is exactly `x` years older than the
#' one-year-olds she contributes.
#'
#' @inheritParams lambda_mpm
#' @param type Character. `"stable"` (the default) or `"cohort"`.
#'
#' @return Numeric scalar. Generation time in years (`NA` if there is no
#'   reproduction).
#'
#' @seealso [lambda_mpm()], [r0_mpm()], [stable_age_mpm()]
#'
#' @examples
#' scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
#'                  fec=1.5, dur=9, ramp=FALSE)
#' mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
#' gen_time_mpm(mat)
#' gen_time_mpm(mat, type="cohort")
#' log(r0_mpm(mat)) / log(lambda_mpm(mat))   # a third definition, in between
#'
#' @export
gen_time_mpm <- function(mat,type=c("stable","cohort")){
  type = match.arg(type)
  d = disc_repro(mat, if(type=="stable") lambda_mpm(mat) else 1)
  w = d$w; n = length(w); x = 1:n
  if(sum(w)==0) return(NA_real_)
  if(!is.finite(w[n])) return(Inf)
  # the tail of the last class has mean age n + q/(1-q)
  x[n] = n + d$q/(1-d$q)
  sum(x*w)/sum(w)
}

#' Stable age distribution of an unrolled matrix
#'
#' Computes the stable age distribution for a matrix built by [do_unroll()]:
#' the proportion of the population in each class once it grows at lambda,
#' `w_x proportional to l_x lambda^(-x)`. This is the right eigenvector of the
#' matrix, obtained without an eigen-decomposition.
#'
#' @details
#' The classes are those of the matrix: ages 1, 2, ... at the pre-breeding
#' census. Without a maximum age the last class holds all adults, and its
#' proportion is the sum over all adult ages.
#'
#' @inheritParams lambda_mpm
#'
#' @return Numeric vector with one proportion per class, summing to 1.
#'
#' @seealso [repro_value_mpm()], [lambda_mpm()]
#'
#' @examples
#' scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
#'                  fec=1.5, dur=9, ramp=FALSE)
#' mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
#' w <- stable_age_mpm(mat)
#' w[length(w)]   # proportion of adults
#'
#' @export
stable_age_mpm <- function(mat){
  p = lxmx(mat)
  lam = lambda_mpm(mat)
  n = length(p$l)
  if(lam<=p$a) return(as.numeric(1:n==n))
  w = p$l*lam^(-(1:n))
  w[n] = w[n]/(1-p$a/lam)
  w/sum(w)
}

#' Reproductive values of an unrolled matrix
#'
#' Computes the reproductive value of each class for a matrix built by
#' [do_unroll()]: the relative contribution of an individual of that age to
#' future population growth,
#' `v_x = (lambda^(x-1) / l_x) sum_(y >= x) l_y m_y lambda^(-y)`, scaled so
#' that age 1 has value 1. This is the left eigenvector of the matrix,
#' obtained without an eigen-decomposition.
#'
#' @inheritParams lambda_mpm
#'
#' @return Numeric vector with one value per class; the first is 1. All zero
#'   if there is no reproduction.
#'
#' @seealso [stable_age_mpm()], [lambda_mpm()]
#'
#' @examples
#' scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
#'                  fec=1.5, dur=9, ramp=FALSE)
#' mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
#' repro_value_mpm(mat)
#'
#' @export
repro_value_mpm <- function(mat){
  lam = lambda_mpm(mat)
  d = disc_repro(mat,lam)
  n = length(d$w)
  if(sum(d$w)==0 || !is.finite(d$w[n])) return(numeric(n))
  v = lam^(0:(n-1))/d$p$l*rev(cumsum(rev(d$w)))
  v[d$p$l==0] = 0
  v/v[1]
}

#' Life expectancy from an unrolled matrix
#'
#' Computes the expected number of further years lived by an individual of
#' age 1 for a matrix built by [do_unroll()], `sum_x l_x - 1/2`, where `l_x`
#' is survival from age 1 to age `x` and deaths are taken to fall, on
#' average, half-way between censuses. Adding 1 gives the expected age at
#' death of an individual that reaches age 1.
#'
#' @inheritParams lambda_mpm
#'
#' @return Numeric scalar. Life expectancy at age 1, in years (`Inf` if the
#'   last class has a self-loop of 1).
#'
#' @seealso [gen_time_mpm()]
#'
#' @examples
#' scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
#'                  fec=1.5, dur=9, ramp=FALSE)
#' mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
#' life_expect_mpm(mat)
#'
#' @export
life_expect_mpm <- function(mat){
  p = lxmx(mat)
  n = length(p$l)
  if(p$l[n]>0) p$l[n] = if(p$a<1) p$l[n]/(1-p$a) else Inf
  sum(p$l) - 0.5
}
