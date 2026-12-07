sens_sc <- function(sc,...) sens_mpm(sc$fysurv, sc$jsurv, sc$asurv, sc$fec, sc$dur, ...)
row_of <- function(s,p) s[s$parameter==p,]

test_that("sensitivities match the Euler-Lotka derivatives for one fixed stage", {
  # lambda^N (lambda - a) = f fys s^N
  fys = 0.45; s = 0.75; a = 0.96; f = 1.5; N = 9
  sn = sens_sc(gen_scen(fys, s, a, f, N, FALSE))
  expect_equal(sn$parameter, c("fys","js1","as","f","t1"))
  lam = lambda_mpm(do.call(do_unroll, unname(gen_scen(fys, s, a, f, N, FALSE))))
  den = (N+1)*lam^N - a*N*lam^(N-1)
  expect_equal(row_of(sn,"f")$sensitivity, fys*s^N/den, tolerance=1e-6)
  expect_equal(row_of(sn,"fys")$sensitivity, f*s^N/den, tolerance=1e-6)
  expect_equal(row_of(sn,"js1")$sensitivity, f*fys*N*s^(N-1)/den, tolerance=1e-6)
  expect_equal(row_of(sn,"as")$sensitivity, lam^N/den, tolerance=1e-6)
  expect_equal(row_of(sn,"f")$elasticity, row_of(sn,"fys")$elasticity, tolerance=1e-6)
  l = function(d) lambda_mpm(do.call(do_unroll, unname(gen_scen(fys, s, a, f, d, FALSE))))
  expect_equal(row_of(sn,"t1")$sensitivity, (l(10)-l(8))/2, tolerance=1e-10)
  expect_lt(row_of(sn,"t1")$sensitivity, 0)
})

test_that("sensitivities work with stages, ramps, variable durations and a maximum age", {
  sc = gen_scen(0.45, data.frame(mean=c(0.6,0.8),min=c(0.4,0.7)), data.frame(mean=0.96,old_age=30,max_age=40),
                1.5, data.frame(dur=c(3,5),min=c(2,3),max=c(4,8)), TRUE)
  sn = sens_sc(sc)
  expect_equal(sn$parameter, c("fys","js1","js2","as","f","t1","t2"))
  expect_true(all(sn$sensitivity[1:5]>0) && all(sn$sensitivity[6:7]<0))
  expect_equal(sn$value, c(0.45,0.6,0.8,0.96,1.5,3,5))
  expect_equal(sn$elasticity[1], sn$elasticity[5], tolerance=1e-6)
})

test_that("sensitivities handle fecundity tables, duration tables and short stages", {
  sc = gen_scen(0.45, c(0.6,0.8), 0.96, data.frame(age=c(6,20),fec=c(1,3)),
                list(1, data.frame(dur=3:5,prob=c(0.2,0.5,0.3))), FALSE)
  sn = sens_sc(sc)
  expect_true(is.na(row_of(sn,"f")$sensitivity) && is.na(row_of(sn,"f")$value))
  expect_equal(row_of(sn,"f")$elasticity, row_of(sn,"fys")$elasticity, tolerance=1e-6)
  l = function(d1,sh) lambda_mpm(do_unroll(0.45, sc$jsurv, sc$asurv, sc$fec, list(d1, data.frame(dur=3:5+sh,prob=c(0.2,0.5,0.3)))))
  expect_equal(row_of(sn,"t1")$sensitivity, l(2,0)-l(1,0), tolerance=1e-10)   # cannot be a year shorter
  expect_equal(row_of(sn,"t2")$sensitivity, (l(1,1)-l(1,-1))/2, tolerance=1e-10)
})
