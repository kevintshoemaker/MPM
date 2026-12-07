chk <- function(fys=0.45, js=data.frame(mean=0.75), as=data.frame(mean=0.96), f=1.5, t=data.frame(dur=9))
  init_input_check(fys,js,as,f,t)
sen <- function(old,max) data.frame(mean=0.96,old_age=old,max_age=max)

test_that("valid inputs pass", {
  expect_null(chk())
  expect_null(chk(js=data.frame(mean=c(0.5,0.8),min=c(NA,0.6)), t=data.frame(dur=c(3,4.5))))
  expect_null(chk(as=sen(60,60), t=data.frame(dur=9,min=6,max=13)))
  expect_null(chk(fys=0, f=0, as=data.frame(mean=1)))
})

test_that("survival rates must be probabilities", {
  expect_error(chk(fys=1.2), "first-year survival")
  expect_error(chk(fys=c(0.1,0.2)), "single value")
  expect_error(chk(fys="a"), "first-year survival")
  expect_error(chk(js=data.frame(mean=1.1)), "juvenile survival")
  expect_error(chk(js=data.frame(mean=NA_real_)), "juvenile survival")
  expect_error(chk(js=data.frame(mean=0.7,min=-0.1)), "juvenile survival")
  expect_error(chk(as=data.frame(mean=1.5)), "adult survival")
})

test_that("adult survival has one row and the expected columns", {
  expect_error(chk(as=data.frame(mean=c(0.9,0.95))), "one row")
  expect_error(chk(as=data.frame(mean="a")), "numeric")
  expect_error(chk(as=data.frame(mean=0.96,max_age=60)), "1 column")
  expect_error(chk(as=data.frame(surv=0.96)), "1 column")
  expect_error(chk(as=0.96), "data frame")
})

test_that("fecundity is a single non-negative number", {
  expect_error(chk(f=-1), "negative")
  expect_error(chk(f=c(1,2)), "single value")
  expect_error(chk(f="a"), "numeric")
})

test_that("durations are positive and consistent", {
  expect_error(chk(t=data.frame(dur=0)), "positive")
  expect_error(chk(t=data.frame(dur=-2)), "positive")
  expect_error(chk(t=data.frame(dur=9,min=6)), "1 column or 3 columns")
  expect_error(chk(t=data.frame(dur=9,min=10,max=13)), "between the minimum and maximum")
  expect_error(chk(t=data.frame(dur=c(3,4))), "one row per juvenile stage")
})

test_that("senescence ages are checked", {
  expect_error(chk(as=sen(80,60)), "old_age <= max_age")
  expect_error(chk(as=sen(50.5,60)), "whole numbers")
  expect_error(chk(as=sen(9,9)), "greater than the total duration")
  expect_error(chk(as=sen(12,13), t=data.frame(dur=9,min=6,max=13)), "greater than the total duration")
  expect_null(chk(as=sen(10,10)))
})

test_that("the do_*() functions run the checks", {
  sc = gen_scen(0.45, 0.75, 1.2, 1.5, 9, FALSE)
  expect_error(do_unroll(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur), "adult survival")
  expect_error(do_aas(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur), "adult survival")
  expect_error(suppressWarnings(do_fas(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur)), "adult survival")
})

test_that("duration tables and the sd column are checked", {
  tab = function(dur,prob) list(data.frame(dur=dur,prob=prob))
  expect_null(chk(t=tab(8:10,c(0.25,0.5,0.25))))
  expect_null(chk(t=data.frame(dur=9,min=6,max=13,sd=2)))
  expect_null(chk(t=data.frame(dur=9,min=6,max=13,sd=NA)))
  expect_error(chk(t=data.frame(dur=9,min=6,max=13,sd=-1)), "standard deviation")
  expect_error(chk(t=tab(8:10,c(0.25,0.5,0.5))), "sum to 1")
  expect_error(chk(t=tab(c(8,8.5),c(0.5,0.5))), "whole numbers")
  expect_error(chk(t=tab(c(8,8),c(0.5,0.5))), "distinct")
  expect_error(chk(t=list(data.frame(dur=8))), "'dur' and 'prob'")
  expect_error(chk(t=list(9,9)), "one element per juvenile stage")
  expect_error(chk(t=list("a")), "positive number or a data frame")
  expect_error(chk(t=9), "data frame, or a list")
  expect_error(chk(as=data.frame(mean=0.9,old_age=10,max_age=10), t=tab(8:10,c(0.25,0.5,0.25))), "max_age")
})
