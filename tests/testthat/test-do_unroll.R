unroll_sc <- function(...){
  sc = gen_scen(...)
  do_unroll(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur)
}
subdiag <- function(m) m[cbind(2:nrow(m),1:(nrow(m)-1))]

test_that("unroll matches AAS for single fixed-duration stage", {
  scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
                   fec=1.5, dur=9, ramp=FALSE)
  mat_aas    <- do_aas(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
  mat_unroll <- do_unroll(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)
  expect_equal(popbio::lambda(mat_aas), popbio::lambda(mat_unroll), tolerance=1e-5)
})

test_that("FAS gives higher lambda than AAS in typical application", {
  scen <- gen_scen(fysurv=0.45, jsurv=0.75, asurv=0.96,
                   fec=1.5, dur=9, ramp=FALSE)
  lam_aas <- popbio::lambda(do_aas(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur))
  lam_fas <- popbio::lambda(suppressWarnings(do_fas(scen$fysurv, scen$jsurv, scen$asurv, scen$fec, scen$dur)))
  expect_gt(lam_fas, lam_aas)
})

test_that("a survival ramp starts at the first age of its own stage", {
  js = data.frame(mean=c(0.5,0.7,0.85),min=c(0.3,0.6,0.8))
  m = unroll_sc(0.45, js, 0.95, 2.29, c(2,4,3), FALSE)
  s = subdiag(m)
  expect_equal(s[1:2], ramp_fun(0.5,0.3,0.7,3))
  expect_equal(s[3:6], ramp_fun(0.7,0.6,0.85,5))
  expect_equal(s[7:9], ramp_fun(0.85,0.8,0.95,4))
  expect_equal(c(mean(s[1:2]),mean(s[3:6]),mean(s[7:9])), js$mean, tolerance=1e-4)
})

test_that("variable durations with min = max equal fixed durations", {
  fixed = unroll_sc(0.45, c(0.6,0.8), 0.96, 1.5, c(3,4), FALSE)
  vari = unroll_sc(0.45, c(0.6,0.8), 0.96, 1.5, data.frame(dur=c(3,4),min=c(3,4),max=c(3,4)), FALSE)
  expect_equal(vari, fixed)
})

test_that("an integer stage followed by a non-integer stage matures", {
  m = unroll_sc(0.45, c(0.6,0.8), 0.96, 1.5, c(3,4.5), FALSE)
  expect_equal(subdiag(m), c(0.6,0.6,0.6,0.8,0.8,0.8,0.8,0.88))
  expect_equal(m[1,], c(rep(0,7),0.5,1)*1.5*0.45)
  expect_equal(m[9,9], 0.96)
})

test_that("a one-year juvenile stage gives a 2 x 2 matrix", {
  expect_equal(unroll_sc(0.45, 0.75, 0.96, 1.5, 1, FALSE), matrix(c(0,0.75,1.5*0.45,0.96),2,2))
})
