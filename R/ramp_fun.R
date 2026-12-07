#' Generate a within-stage survival ramp
#'
#' Computes annual survival rates that increase (or decrease) monotonically
#' from a starting value to an ending value while matching a specified mean.
#'
#' @details
#' The curve has `y` points, `i = 1, ..., y`:
#' `s_i = sa + (sz - sa) (1 - exp(-k (i - 1))) / (1 - exp(-k (y - 1)))`,
#' so that `s_1 = sa` and `s_y = sz`. The curvature `k` is found by
#' one-dimensional optimization (over -10 to 10) so that the mean of the
#' included points equals `sm`; the mean is matched to about four decimal
#' places. `sm` must lie between `sa` and `sz`, otherwise no such curve
#' exists and the most strongly curved one is returned.
#'
#' The end points can be left out of both the mean and the returned vector.
#' [do_unroll()] always leaves out the last point, which stands for the
#' survival of the next stage, and leaves out the first point when the ramp
#' starts from the survival of the previous stage.
#'
#' @param sm Numeric scalar. Target **mean** survival across the included
#'   points.
#' @param sa Numeric scalar. Survival at the **start** of the curve.
#' @param sz Numeric scalar. Survival at the **end** of the curve. In
#'   [do_unroll()] this is the mean survival of the next stage.
#' @param y Whole number of at least 2. Number of points on the curve,
#'   counting both end points.
#' @param include_first Logical. Whether to include the first point in the
#'   mean and in the result. Default `TRUE`.
#' @param include_last Logical. Whether to include the last point in the mean
#'   and in the result. Default `FALSE`.
#'
#' @return Numeric vector of annual survival rates: the `y` points of the
#'   curve without any excluded end point.
#'
#' @examples
#' # Nine years of survival rising from 0.5 toward 0.95, with mean 0.8
#' r <- ramp_fun(sm=0.8, sa=0.5, sz=0.95, y=10)
#' plot(r, type="l", ylab="Survival", xlab="Year within stage")
#' mean(r)   # 0.8
#'
#' @export
ramp_fun = function(sm,sa,sz,y,include_first=TRUE,include_last=FALSE){
  if(length(y)!=1 || is.na(y) || y%%1!=0 || y<2) stop("'y' must be a whole number of at least 2")
  include = rep(TRUE,y)
  include[1] = include_first; include[y]=include_last
  ramp_at(sm,sa,sz,(0:(y-1))[include],y-1)
}

#' Survival ramp at given positions
#'
#' Internal. The curve behind [ramp_fun()], evaluated at any positions `u`
#' between 0 (survival `sa`) and `U` (survival `sz`):
#' `s(u) = sa + (sz - sa) (1 - exp(-k u)) / (1 - exp(-k U))`, with `k` chosen
#' so that the mean over `u` is `sm`. The positions need not be whole numbers,
#' which is what [do_unroll()] needs when a stage starts or ends part-way
#' through a year.
#'
#' @inheritParams ramp_fun
#' @param u Numeric vector. Positions at which survival is wanted.
#' @param U Numeric scalar. Position of the end of the curve.
#'
#' @return Numeric vector of survival rates, one per element of `u`.
#'
#' @keywords internal
ramp_at = function(sm,sa,sz,u,U){
  s = function(k) sa + (sz-sa) * ( (1-exp(-k * u ) ) / (1-exp(-k * U ) ) )
  k = optimize(function(k) (mean(s(k))-sm)^2, c(-10,10))$minimum
  s(k)
}
