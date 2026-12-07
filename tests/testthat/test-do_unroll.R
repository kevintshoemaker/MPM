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

test_that("a ramp from first-year survival matches the mean juvenile survival", {
  s = subdiag(unroll_sc(0.3, 0.85, 0.97, 1.75, 14, TRUE))
  expect_equal(mean(s[1:14]), 0.85, tolerance=1e-4)
  expect_true(all(diff(s[1:14])>0))
  expect_gt(s[1], 0.3)
})

test_that("senescence lowers lambda", {
  js = data.frame(mean=0.75,min=0.5); dur = data.frame(dur=9,min=6,max=13)
  sen = unroll_sc(0.45, js, data.frame(mean=0.95,old_age=80,max_age=100), 1.29, dur, TRUE)
  nosen = unroll_sc(0.45, js, 0.95, 1.29, dur, TRUE)
  expect_equal(dim(sen), c(100,100))
  expect_lt(lambda_mpm(sen), lambda_mpm(nosen))
})

test_that("a non-integer duration falls between its neighbours", {
  for(as in list(0.96, data.frame(mean=0.96,old_age=80,max_age=100))){
    lam = sapply(c(9,9.4,10), function(d) lambda_mpm(unroll_sc(0.45, 0.75, as, 1.5, d, FALSE)))
    expect_true(lam[1] > lam[2] && lam[2] > lam[3])
  }
})

test_that("variable duration with the same mean changes lambda only slightly", {
  fixed = lambda_mpm(unroll_sc(0.45, 0.75, 0.96, 1.5, 9, FALSE))
  vari = lambda_mpm(unroll_sc(0.45, 0.75, 0.96, 1.5, data.frame(dur=9,min=6,max=13), FALSE))
  expect_equal(vari, fixed, tolerance=0.005)
  expect_gt(vari, fixed)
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

test_that("a ramp on a stage of non-integer duration covers the ages in its span", {
  s = subdiag(unroll_sc(0.45, data.frame(mean=0.75,min=0.5), 0.95, 2.29, 4.5, FALSE))
  r = ramp_at(0.75, 0.5, 0.95, 0:4, 4.5)
  expect_equal(mean(r), 0.75, tolerance=1e-4)
  expect_equal(s[1:4], r[1:4])
  expect_equal(s[5], 0.5*r[5] + 0.5*0.95)
})

test_that("a ramp is applied to a stage that starts part-way through a year", {
  js = data.frame(mean=c(0.6,0.8),min=c(0.4,0.7))
  s = subdiag(unroll_sc(0.45, js, 0.96, 1.5, c(2.5,4.5), FALSE))
  r2 = ramp_at(0.8, 0.7, 0.96, 4:7-3.5, 4.5)
  expect_equal(mean(r2), 0.8, tolerance=1e-4)
  expect_equal(s[4:6], r2[1:3])   # some individuals are adult by age 7
  expect_true(all(diff(s[4:7])>0))
})

test_that("ramp_fun() needs a whole number of points", {
  expect_error(ramp_fun(0.8,0.5,0.95,5.5), "whole number")
  expect_equal(ramp_fun(0.8,0.5,0.95,10), ramp_at(0.8,0.5,0.95,0:8,9))
})

test_that("a duration table gives the same matrix as the mean, min, max form", {
  J = data.frame(mean=0.75); A = data.frame(mean=0.95)
  a = do_unroll(0.45, J, A, 2.29, data.frame(dur=9,min=6,max=13))
  expect_equal(do_unroll(0.45, J, A, 2.29, vari_dur(9,6,13)), a)
  expect_equal(do_unroll(0.45, J, A, 2.29, list(vari_dur(9,6,13))), a)
  expect_equal(do_unroll(0.45, J, A, 2.29, data.frame(dur=9,min=6,max=13,sd=NA)), a)
})

test_that("the standard deviation of a variable duration can be set", {
  J = data.frame(mean=0.75); A = data.frame(mean=0.95)
  a = do_unroll(0.45, J, A, 2.29, data.frame(dur=9,min=6,max=13))
  b = do_unroll(0.45, J, A, 2.29, data.frame(dur=9,min=6,max=13,sd=2))
  expect_equal(b, do_unroll(0.45, J, A, 2.29, list(vari_dur(9,6,13,sdd=2))))
  expect_gt(lambda_mpm(b), lambda_mpm(a))
})

test_that("a list mixes fixed durations and duration tables", {
  tab = data.frame(dur=c(3,5,4,9), prob=c(0.2,0.3,0.5,0))
  sc = gen_scen(0.45, c(0.6,0.8), 0.96, 1.5, list(3,tab), FALSE)
  m = do_unroll(sc$fysurv, sc$jsurv, sc$asurv, sc$fec, sc$dur)
  expect_equal(dim(m), c(9,9))   # 3 + longest duration with positive probability + 1
  expect_equal(m[1,], c(0,0,0,0,0,0,0.2,0.7,1)*1.5*0.45)
  expect_equal(subdiag(m)[1:5], c(0.6,0.6,0.6,0.8,0.8))
  point = list(3, data.frame(dur=4,prob=1))
  expect_equal(do_unroll(0.45, sc$jsurv, sc$asurv, 1.5, point), unroll_sc(0.45, c(0.6,0.8), 0.96, 1.5, c(3,4), FALSE))
})

test_that("do_aas() and do_fas() use the mean of a duration table", {
  sc = gen_scen(0.45, 0.75, 0.96, 1.5, 9, FALSE)
  tab = list(data.frame(dur=8:10, prob=c(0.25,0.5,0.25)))
  expect_warning(m <- do_aas(sc$fysurv, sc$jsurv, sc$asurv, sc$fec, tab), "mean durations")
  expect_equal(m, do_aas(sc$fysurv, sc$jsurv, sc$asurv, sc$fec, sc$dur))
})

test_that("fecundity by age reduces to constant fecundity", {
  sc = gen_scen(0.45, 0.75, 0.96, 1.5, 9, FALSE)
  m = do_unroll(sc$fysurv, sc$jsurv, sc$asurv, sc$fec, sc$dur)
  expect_equal(do_unroll(sc$fysurv, sc$jsurv, sc$asurv, data.frame(age=5,fec=1.5), sc$dur), m)
  long = do_unroll(sc$fysurv, sc$jsurv, sc$asurv, data.frame(age=c(10,30),fec=c(1.5,1.5)), sc$dur)
  expect_equal(dim(long), c(30,30))
  expect_equal(lambda_mpm(long), lambda_mpm(m), tolerance=1e-12)
  expect_equal(r0_mpm(long), r0_mpm(m), tolerance=1e-12)
})

test_that("fecundity by age is interpolated and applies to adults only", {
  sc = gen_scen(0.45, 0.75, 0.96, data.frame(age=c(25,5),fec=c(3,1)), 9, FALSE)
  m = do_unroll(sc$fysurv, sc$jsurv, sc$asurv, sc$fec, sc$dur)
  expect_equal(dim(m), c(25,25))
  expect_equal(m[1,], c(rep(0,9), 1+2*(10:25-5)/20)*0.45)
  expect_equal(m[25,25], 0.96)
  lam = function(f) lambda_mpm(do_unroll(sc$fysurv, sc$jsurv, sc$asurv, f, sc$dur))
  expect_true(lambda_mpm(m) > lam(1) && lambda_mpm(m) < lam(3))
  sen = data.frame(mean=0.96,old_age=40,max_age=40)
  ms = do_unroll(sc$fysurv, sc$jsurv, sen, data.frame(age=c(10,60),fec=c(1,6)), sc$dur)
  expect_equal(dim(ms), c(40,40))
  expect_equal(ms[1,40], (1+5*30/50)*0.45)
})

test_that("fecundity by age is checked, and refused by the stage-based methods", {
  sc = gen_scen(0.45, 0.75, 0.96, 1.5, 9, FALSE)
  un = function(f) do_unroll(sc$fysurv, sc$jsurv, sc$asurv, f, sc$dur)
  expect_error(un(data.frame(age=c(10,10),fec=c(1,2))), "distinct")
  expect_error(un(data.frame(age=10,fec=-1)), "negative")
  expect_error(un(data.frame(age=10)), "'age' and 'fec'")
  expect_error(do_aas(sc$fysurv, sc$jsurv, sc$asurv, data.frame(age=10,fec=1), sc$dur), "only supported by do_unroll")
  expect_error(suppressWarnings(do_fas(sc$fysurv, sc$jsurv, sc$asurv, data.frame(age=10,fec=1), sc$dur)), "only supported by do_unroll")
})
