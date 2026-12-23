# Rates-by-age core ---------------------------------

test_that("the core builds the same table as rate_table()", {
  a = rates_age(c(.5,.6,.9),c(0,.4,1),c(2,2,3),.3)
  b = rate_table(surv=c(.5,.6,.9),to=c(2,3,3),frac_repro=c(0,.4,1),fec=c(2,2,3),fys=.3,
                 classes=data.frame(name=paste0("age",1:3),age=1:3))
  expect_identical(a,b)
  expect_equal(unname(rate_matrix(a)),rbind(c(0,.4*2*.3,3*.3),c(.5,0,0),c(0,.6,.9)))
  expect_equal(unname(rate_matrix(rates_age(c(.5,.6,.9),c(0,.4,1),c(2,2,3),.3,loop=FALSE))[3,3]),0)
})

test_that("do_unroll() is its stage inputs passed through the core", {
  js = data.frame(mean=0.75,min=0.5); as = data.frame(mean=0.95,old_age=30,max_age=40)
  f = data.frame(age=c(10,25),fec=c(1,3)); t = data.frame(dur=9,min=6,max=13)
  v = unroll_ages(0.45,js,as,f,t)
  expect_length(v$surv,40); expect_length(v$mature,40); expect_length(v$fec,40)
  expect_false(v$loop)
  expect_equal(range(v$mature),c(0,1))
  rt = rates_age(v$surv,v$mature,v$fec,0.45,v$loop)
  expect_identical(unname(rate_matrix(rt)),do_unroll(0.45,js,as,f,t))
  expect_equal(rt$classes$age,1:40)
})

test_that("several rate sets at once equal one call each", {
  s = rbind(c(.5,.6,.9),c(.4,.7,.8)); m = c(0,.4,1); fe = rbind(c(2,2,3),c(1,1,4)); fy = c(.3,.5)
  rt = rates_age(s,m,fe,fy)
  expect_equal(nrow(rt$surv),2)
  for(i in 1:2) expect_identical(rate_matrix(rt,i),rate_matrix(rates_age(s[i,],m,fe[i,],fy[i])))
  expect_error(rates_age(s,m[1:2],fe,fy),"one value per age")
  expect_error(rates_age(s,m,fe,c(.1,.2,.3)),"number of rate sets")
  expect_error(rates_age(c(.5,1.2),c(0,1),c(1,1),.3),"surv")
})
