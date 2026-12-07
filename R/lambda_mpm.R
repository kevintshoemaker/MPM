# Lambda and R0 from survivorship and fertility ---------------------------------

#' Survivorship and fertility schedule of an unrolled matrix
#'
#' Internal helper. Reads survival from the subdiagonal and fertility from the
#' first row of a matrix built by [do_unroll()], and stops if the matrix has
#' any other non-zero entry apart from a self-loop in the last class, or if
#' age 1 reproduces.
#'
#' @param mat Square numeric matrix from [do_unroll()].
#'
#' @return A list with `c`, the products `l_x m_x` for ages `x = 1..n`; `a`,
#'   the self-loop of the last class (0 if there is none); and `l`, survival
#'   from age 1 to each age.
#'
#' @keywords internal
lxmx <- function(mat){
  if(!is.matrix(mat) || !is.numeric(mat) || nrow(mat)!=ncol(mat) || nrow(mat)<2) stop("'mat' must be a square numeric matrix with at least two classes")
  n = nrow(mat)
  ix = cbind(2:n,1:(n-1))
  z = mat; z[1,] = 0; z[ix] = 0; z[n,n] = 0
  if(any(z!=0) || any(mat<0) || mat[1,1]!=0) stop("'mat' must be an age-based matrix from do_unroll(): fertility in the first row (none at age 1), survival on the subdiagonal and, optionally, a self-loop in the last class")
  l = c(1,cumprod(mat[ix]))
  list(c=l*mat[1,], a=mat[n,n], l=l)
}

#' Population growth rate of an unrolled matrix without an eigen-decomposition
#'
#' Computes lambda for a matrix built by [do_unroll()] as the root of the
#' Euler-Lotka equation `sum_x l_x m_x lambda^(-x) = 1`, where `l_x` is
#' survival from age 1 to age `x` and `m_x` is the fertility of age `x`. A
#' self-loop in the last class (adults with no maximum age) is included as an
#' infinite geometric tail. The result equals the dominant eigenvalue of the
#' matrix (as returned, for example, by `popbio::lambda()`), but is much
#' faster to compute for large matrices: about 50 times faster for a
#' 120 x 120 matrix.
#'
#' @param mat Square numeric matrix from [do_unroll()]: fertility in the first
#'   row, survival on the subdiagonal and, optionally, a self-loop in the last
#'   class. Matrices from [do_aas()] and [do_fas()] are not accepted.
#' @param tol Numeric scalar. Convergence tolerance on the Newton step in
#'   `log(lambda)`.
#' @param maxit Integer. Maximum number of Newton steps.
#'
#' @return Numeric scalar. The asymptotic population growth rate lambda.
#'
#' @seealso [r0_mpm()], [do_unroll()]
#'
#' @examples
#' scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
#'                  fec=1.5, dur=9, ramp=FALSE)
#' mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
#' lambda_mpm(mat)
#' max(Re(eigen(mat)$values))   # the same, from the eigen-decomposition
#'
#' # constant adult survival with a maximum age of 60
#' scen2 <- gen_scen(fysurv=0.45, jsurv=0.75,
#'                   asurv=data.frame(mean=0.96, old_age=60, max_age=60),
#'                   fec=1.5, dur=9, ramp=FALSE)
#' mat2 <- do_unroll(scen2$fysurv, scen2$jsurv, scen2$asurv, scen2$fec, scen2$dur)
#' lambda_mpm(mat2)
#'
#' @export
lambda_mpm <- function(mat,tol=1e-13,maxit=100){
  p = lxmx(mat)
  cc = p$c; a = p$a; n = length(cc); x = 1:n
  if(sum(cc)==0) return(a)
  # start at or below the root:  each term of the sum is <= 1 there
  lam = max(cc^(1/x))
  if(cc[n]>0 && a>0) lam = max(lam, a + cc[n]/(a+cc[n]^(1/n))^(n-1), a*(1+4*.Machine$double.eps))
  u = log(lam)
  # G(u) = sum_x l_x m_x lambda^(-x), last term times lambda/(lambda-a);  solve log G = 0
  conv = FALSE
  for(i in 1:maxit){
    lam = exp(u)
    tm = cc*exp(-x*u)
    k = if(cc[n]>0) lam/(lam-a) else 1
    tm[n] = tm[n]*k
    G = sum(tm)
    dG = -sum(x*tm) - tm[n]*(k-1)
    step = log(G)*G/dG
    if(i==1 && step>0) return(max(lam,a))
    u = u - step
    if(abs(step) < tol){ conv = TRUE; break }
  }
  if(!conv) warning("lambda_mpm() did not converge in ", maxit, " iterations")
  max(exp(u),a)
}

#' Lifetime replacement (R0) of an unrolled matrix
#'
#' Computes the net reproductive rate `R0 = sum_x l_x m_x` for a matrix built
#' by [do_unroll()], where `l_x` is survival from age 1 to age `x` and `m_x`
#' is the fertility of age `x`. A self-loop in the last class (adults with no
#' maximum age) is included as an infinite geometric tail. Because the
#' matrices follow a pre-breeding census, with first-year survival folded into
#' fertility, `R0` is the expected number of female offspring surviving to
#' age 1 that a female aged 1 produces over her remaining life. `R0 < 1`
#' exactly when lambda `< 1`.
#'
#' @inheritParams lambda_mpm
#'
#' @return Numeric scalar. The lifetime replacement rate R0 (`Inf` if the
#'   last class reproduces and has a self-loop of 1).
#'
#' @seealso [lambda_mpm()], [do_unroll()]
#'
#' @examples
#' scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
#'                  fec=1.5, dur=9, ramp=FALSE)
#' mat <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
#' r0_mpm(mat)
#'
#' @export
r0_mpm <- function(mat){
  # R0 = sum_x l_x m_x, last term times 1/(1-a)
  p = lxmx(mat)
  n = length(p$c)
  if(p$c[n]>0) p$c[n] = if(p$a<1) p$c[n]/(1-p$a) else Inf
  sum(p$c)
}
