msd <- function(d) c(sum(d$prob*d$dur), sqrt(sum(d$prob*(d$dur-sum(d$prob*d$dur))^2)))

test_that("vari_dur() matches the requested mean and standard deviation", {
  cases = list(c(9,6,13), c(9,5,12), c(4,2,5), c(14,10,18), c(23,17,29), c(7.3,5,11))
  for(k in cases){
    d = vari_dur(k[1],k[2],k[3])
    expect_equal(sum(d$prob), 1)
    expect_equal(msd(d), c(k[1],(k[3]-k[2])/5), tolerance=1e-10)
    expect_true(all(diff(log(d$prob),differences=2) < 1e-10))
  }
})

test_that("vari_dur() has the closed form p ~ exp(a x + b x^2)", {
  expect_equal(vari_dur(7,6,8)$prob, c(0.08,0.84,0.08))
  d = vari_dur(9,6,13)
  expect_equal(max(abs(diff(log(d$prob),differences=3))), 0, tolerance=1e-8)
})

test_that("sdd sets the standard deviation", {
  expect_equal(msd(vari_dur(9,5,12,sdd=2)), c(9,2), tolerance=1e-10)
  expect_equal(vari_dur(9,6,13,sdd=1.4), vari_dur(9,6,13))
})

test_that("one or two possible durations need no solve", {
  expect_equal(vari_dur(5,5,5), data.frame(dur=5L,prob=1))
  expect_equal(vari_dur(4.25,4,5)$prob, c(0.75,0.25))
  expect_equal(vari_dur(5,4,5)$prob, c(0,1))
})

test_that("a mean outside the range is an error", {
  expect_error(vari_dur(9,10,12), "between the minimum and maximum")
})

test_that("unattainable standard deviations keep the mean and warn", {
  expect_warning(d <- vari_dur(6,6,8), "not attainable")
  expect_equal(d$prob, c(1,0,0))
  expect_warning(d <- vari_dur(6.2,6,10,sdd=2), "not attainable")
  expect_equal(msd(d)[1], 6.2, tolerance=1e-10)
  expect_true(all(diff(log(d$prob),differences=2) < 1e-10))
  expect_warning(d <- vari_dur(7.5,5,10,sdd=0.1), "not attainable")
  expect_equal(d$prob, c(0,0,0.5,0.5,0,0))
})

test_that("a variable stage with its mean at the minimum equals a fixed stage", {
  u = function(dur){ sc = gen_scen(0.13,0.75,0.97,2,dur,FALSE); do_unroll(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur) }
  expect_warning(v <- u(data.frame(dur=6,min=6,max=8)), "not attainable")
  expect_equal(lambda_mpm(v), lambda_mpm(u(6)), tolerance=1e-12)
})

test_that("an unattainable spread warns once per session unless asked otherwise", {
  old = options(MPM.warn_once = TRUE); on.exit(options(old))
  rm(list=ls(warned), envir=warned)
  expect_warning(vari_dur(6,6,8), "once per session")
  expect_no_warning(vari_dur(6,6,8))
  expect_warning(vari_dur(7,7,9), "not attainable")
  options(MPM.warn_once = FALSE)
  expect_warning(vari_dur(6,6,8), "not attainable")
  expect_warning(vari_dur(6,6,8), "not attainable")
})
