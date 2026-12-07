# Fixture helpers ---------------------------------

fixture_path <- function(f) testthat::test_path("fixtures", f)

# first row, subdiagonal and diagonal of a Leslie-type matrix
leslie_parts <- function(m){
  n = nrow(m)
  list(top=m[1,], sub=m[cbind(2:n,1:(n-1))], dg=diag(m))
}

leslie_build <- function(p){
  n = length(p$top)
  m = matrix(0,n,n)
  diag(m) = p$dg
  m[cbind(2:n,1:(n-1))] = p$sub
  m[1,] = p$top
  m
}

# matrix, or the error message if the call fails
try_mat <- function(expr) tryCatch(suppressWarnings(expr), error=function(e) conditionMessage(e))

run_scen <- function(fun,sc) try_mat(fun(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur))

run_scen_w <- function(fun,sc) fun(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur)

lam_or_na <-function(m) if(is.matrix(m)) popbio::lambda(m) else NA_real_

options(MPM.warn_once = FALSE)   # tests need every warning
