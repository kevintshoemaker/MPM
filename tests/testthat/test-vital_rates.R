# Input helpers ---------------------------------

test_that("plain values give the builder table", {
  x = vital_rates(fys=0.45,js=c(0.70,0.75,0.80),as=0.96,f=1.5,dur=c(10,9,8))
  expect_equal(x,data.frame(fys=0.45,js1=c(0.70,0.75,0.80),as=0.96,f=1.5,dur1=c(10,9,8)))
  two = vital_rates(fys=0.45,js=list(0.6,0.8),as=0.96,f=1.5,dur=list(3,6))
  expect_equal(names(two),c("fys","js1","js2","as","f","dur1","dur2"))
  expect_equal(two,vital_rates(fys=0.45,js=cbind(0.6,0.8),as=0.96,f=1.5,dur=cbind(3,6)))
  # further columns, and names given directly
  y = vital_rates(fys=0.45,js1=0.75,as=0.96,f=1.5,dur1=9,js1_min=NA,dur1_min=7,dur1_max=12,old_age=40,max_age=60)
  expect_equal(nrow(y),1); expect_true(is.numeric(y$js1_min))
  expect_equal(dim(rates_unroll(y)$surv),c(1,60))
  expect_equal(unname(rate_matrix(rates_aas(x),2)),do_aas(0.45,data.frame(mean=0.75),data.frame(mean=0.96),1.5,data.frame(dur=9)))
})

test_that("formulas and functions of covariates", {
  b0 = 2; b1 = -0.4
  m = vital_rates(fys=0.45,js=0.75,as=function(d) 0.9+0.01*d$good,
                  f=~2*plogis(b0+b1*(temp-20)),dur=~pmax(6,pmin(12,round(24-0.7*temp))))
  expect_s3_class(m,"mpm_vital_model")
  expect_output(print(m),"plogis")
  d = data.frame(temp=c(18,21,24),good=c(0,1,2))
  x = m(d)
  expect_equal(x$f,2*plogis(2-0.4*(d$temp-20)))
  expect_equal(x$dur1,c(11,9,7)); expect_equal(x$as,c(0.90,0.91,0.92)); expect_equal(x$js1,rep(0.75,3))
  # the same with the covariates given at once
  expect_equal(vital_rates(fys=0.45,js=0.75,as=function(d) 0.9+0.01*d$good,f=~2*plogis(b0+b1*(temp-20)),
                           dur=~pmax(6,pmin(12,round(24-0.7*temp))),data=d),x)
  # plain values recycle over the covariate table
  expect_equal(nrow(vital_rates(fys=0.45,js=0.75,as=0.9,f=1,dur=5,data=d)),3)
})

test_that("a model made inside a function keeps that function's parameter draws", {
  make = function(slope) vital_rates(fys=0.3,js=0.7,as=0.9,f=~1+slope*rain,dur=4)
  m1 = make(0.5); m2 = make(2)
  d = data.frame(rain=c(0,1))
  expect_equal(m1(d)$f,c(1,1.5)); expect_equal(m2(d)$f,c(1,3))
})

test_that("a tortoise-style model equals the rates computed by hand", {
  set.seed(3); n = 500
  cv = data.frame(baseT=runif(n,16,25),warm=runif(n,0,5),june=runif(n,0,6),spring=runif(n,0,6))
  ma0 = 30; ma1 = -0.8; cs0 = 2; cs1 = 0.2; cs2 = -0.3; pr0 = 0.4; pr1 = -0.2
  ns = 0.4; hs = 0.8; pf = 0.5; phi_h = 0.3; phi_j = 0.85; phi_a = 0.96
  m = vital_rates(fys=phi_h,js=phi_j,as=phi_a,
                  f=~plogis(pr0+pr1*spring)*pmax(0.01,cs0+cs1*baseT+cs2*june)*ns*hs*pf,
                  dur=~pmax(8,pmin(24,round(ma0+ma1*(baseT+warm)))))
  x = m(cv)
  f = plogis(pr0+pr1*cv$spring)*pmax(0.01,cs0+cs1*cv$baseT+cs2*cv$june)*ns*hs*pf
  dur = pmax(8,pmin(24,round(ma0+ma1*(cv$baseT+cv$warm))))
  expect_equal(x,data.frame(fys=phi_h,js1=phi_j,as=phi_a,f=f,dur1=dur))
  rt = rates_aas(x)
  ref = do_aas_exact_vec(js=phi_j,as=phi_a,f=f*phi_h,t=dur)
  expect_equal(rt$surv[,1]*rt$prob[,1,2],ref$mature,tolerance=1e-10,ignore_attr=TRUE)
  expect_equal(lambda_from_rates(rt),ref$lambda,tolerance=1e-10)
})

test_that("errors name the rate, row and column", {
  expect_error(vital_rates(fys=0.45,js=c(0.7,1.2),as=0.96,f=1.5,dur=9),"js out of range \\(row 2, column js1\\)")
  expect_error(vital_rates(fys=0.45,js=0.7,as=0.96,f=1.5),"needs columns js1")
  expect_error(vital_rates(js=0.7,as=0.96,f=1.5,dur=9),"lacks column")
  expect_error(vital_rates(fys=0.45,js=c(0.7,0.8),as=0.96,f=1.5,dur=c(9,8,7)),"gives 2 values for 3 rate sets")
  expect_error(vital_rates(fys=0.45,js=0.7,as=0.96,f="a",dur=9),"'f' must be numbers")
  expect_error(vital_rates(fys=0.45,js=0.7,as=0.96,f=y~x,dur=9,data=data.frame(x=1)),"one-sided")
  expect_error(vital_rates(fys=0.45,js=0.7,as=0.96,f=~letters[x],dur=9,data=data.frame(x=1)),"did not give numbers")
  m = vital_rates(fys=0.45,js=0.7,as=0.96,f=~x,dur=9)
  expect_error(m(3),"data frame")
  expect_error(m(data.frame(x=c(1,-1))),"f out of range \\(row 2\\)")
  expect_error(vital_rates(fys=0.45,js=0.7,js1=0.8,as=0.96,f=1,dur=9),"name, used once")
})

test_that("check_vital_rates() covers the optional columns", {
  x = data.frame(fys=0.45,js1=c(0.70,0.75),as=0.96,f=1.5,dur1=c(10,9))
  expect_identical(check_vital_rates(x),x)
  expect_invisible(check_vital_rates(x))
  expect_error(check_vital_rates(transform(x,js1_min=c(0.2,1.5))),"ramp must be between 0 and 1 \\(row 2\\)")
  expect_error(check_vital_rates(transform(x,dur1_min=c(8,10),dur1_max=12)),"between the minimum and maximum duration \\(row 2\\)")
  expect_error(check_vital_rates(transform(x,old_age=30)),"go together")
  expect_error(check_vital_rates(transform(x,old_age=30,max_age=c(40,9))),"old_age <= max_age|greater than the total duration")
  expect_error(check_vital_rates(as.matrix(x)),"data frame")
})

test_that("prob_from_logits()", {
  temp = c(-1,0,1)
  p = prob_from_logits(-0.5+0.8*temp,ref=c(stay=1))
  expect_equal(colnames(p),c("stay","d2"))
  expect_equal(p[,2],plogis(-0.5+0.8*temp)); expect_equal(rowSums(p),rep(1,3))
  eta = cbind(grow1=-0.5+0.8*temp,grow2=-2+1.2*temp)
  p3 = prob_from_logits(eta,ref=c(stay=1))
  expect_equal(colnames(p3),c("stay","grow1","grow2"))
  expect_equal(p3,cbind(stay=1,exp(eta))/(1+rowSums(exp(eta))))
  # the reference can sit anywhere
  mid = prob_from_logits(eta,ref=2)
  expect_equal(colnames(mid),c("grow1","ref","grow2"))
  expect_equal(unname(mid[,c(2,1,3)]),unname(p3))
  # an effect on one destination moves probability; large logits do not overflow
  expect_true(all(prob_from_logits(eta+c(1,0),ref=1)[,2:3]!=p3[,2:3]))
  big = prob_from_logits(cbind(800,-800),ref=1)
  expect_equal(unname(big[1,]),c(0,1,0))
  # into a rate table
  to = rbind(c(1,2,3),c(2,3,NA),c(3,NA,NA))
  prob = array(0,c(3,3,3)); prob[,1,] = p3; prob[,2,1:2] = prob_from_logits(0.3*temp,ref=1); prob[,3,1] = 1
  rt = rate_table(surv=c(0.3,0.6,0.8),to=to,prob=prob,frac_repro=c(0,0.5,1),fec=c(0,20,60),fys=0.02)
  expect_equal(length(lambda_from_rates(rt)),3)
  expect_error(prob_from_logits(eta),"choose the reference")
  expect_error(prob_from_logits(eta,ref=4),"between 1 and 3")
  expect_error(prob_from_logits(c(1,NA),ref=1),"no missing")
})
