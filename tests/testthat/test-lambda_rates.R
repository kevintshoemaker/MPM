# Lambda and R0 for rate tables ---------------------------------

eig <- function(rt,i) max(Re(eigen(rate_matrix(rt,i),only.values=TRUE)$values))

# R0 as the dominant eigenvalue of F (I - U)^(-1)
r0_eig <- function(rt,i){
  p = rate_matrix(rt,i,parts=TRUE)
  max(Re(eigen(p$F%*%solve(diag(nrow(p$U))-p$U),only.values=TRUE)$values))
}

test_that("unrolled tables: each row equals lambda_mpm() and r0_mpm()", {
  g = expand.grid(fys=0.13,js1=seq(0.70,0.85,0.05),as=c(0.95,0.97,0.99),f=c(0.2,0.85,2,5,15),dur1=6:23)
  rt = rates_unroll(g)
  m = lapply(1:1080,function(i) rate_matrix(rt,i))
  expect_equal(lambda_from_rates(rt),sapply(m,lambda_mpm),tolerance=1e-12)
  expect_equal(r0_from_rates(rt),sapply(m,r0_mpm),tolerance=1e-12)
  rt2 = rates_unroll(transform(g,old_age=120,max_age=120))
  m2 = lapply(1:1080,function(i) rate_matrix(rt2,i))
  expect_equal(lambda_from_rates(rt2),sapply(m2,lambda_mpm),tolerance=1e-12)
  expect_equal(r0_from_rates(rt2),sapply(m2,r0_mpm),tolerance=1e-12)
})

test_that("the reference table", {
  x = data.frame(fys=0.13,js1=0.75,as=0.97,f=0.85,dur1=17)
  y = rates_unroll(transform(x,old_age=120,max_age=120))
  expect_equal(lambda_from_rates(y),0.946873,tolerance=1e-6)
  expect_equal(r0_from_rates(y),0.026486,tolerance=1e-4)
  y = rates_unroll(x)
  expect_equal(lambda_from_rates(y),0.971361,tolerance=1e-6)
  expect_equal(r0_from_rates(y),0.027687,tolerance=1e-4)
  r = rates_unroll(data.frame(fys=0.45,js1=0.75,as=0.96,f=1.5,dur1=9))
  expect_equal(lambda_from_rates(r),1.00741988,tolerance=1e-8)
})

test_that("ramps, variable durations, senescence and fecundity by age", {
  set.seed(4); n = 60
  d = data.frame(fys=runif(n,.1,.6),js1=runif(n,.4,.9),js2=runif(n,.5,.95),as=runif(n,.8,.98),f=runif(n,.2,4),
                 dur1=sample(2:5,n,TRUE),dur2=sample(3:8,n,TRUE),js1_min=runif(n,.2,.4),js2_min=NA_real_)
  d = transform(d,dur1_min=dur1-1,dur1_max=dur1+2,dur2_min=dur2-2,dur2_max=dur2+3,
                old_age=sample(20:30,n,TRUE),max_age=sample(35:50,n,TRUE))
  rt = suppressWarnings(rates_unroll(d,fec_age=data.frame(age=c(8,20),fec=c(0.5,1))))
  m = lapply(1:n,function(i) rate_matrix(rt,i))
  expect_equal(lambda_from_rates(rt),sapply(m,lambda_mpm),tolerance=1e-12)
  expect_equal(r0_from_rates(rt),sapply(m,r0_mpm),tolerance=1e-12)
  expect_equal(lambda_from_rates(rt),sapply(1:n,function(i) eig(rt,i)),tolerance=1e-10)
})

test_that("AAS tables: lambda is the reference lambda, or the eigenvalue when the reference differs", {
  set.seed(5); n = 300
  d = data.frame(fys=runif(n,.05,.6),js1=runif(n,.3,.95),js2=runif(n,.3,.95),js3=runif(n,.3,.95),
                 as=runif(n,.5,.99),f=runif(n,.05,10),dur1=runif(n,1,6),dur2=runif(n,1,8),dur3=runif(n,1,10))
  rt = rates_aas(d)
  expect_equal(lambda_from_rates(rt),rt$lambda_ref,tolerance=1e-12)
  expect_equal(r0_from_rates(rt),sapply(1:n,function(i) r0_eig(rt,i)),tolerance=1e-10)
  bad = rates_aas(transform(d,js1=js1*0.8,f=f*0.5),ref=d)
  lam = lambda_from_rates(bad)
  expect_equal(lam,sapply(1:n,function(i) eig(bad,i)),tolerance=1e-10)
  expect_true(all(lam<bad$lambda_ref))
  expect_equal(r0_from_rates(bad)<1,lam<1)
})

test_that("other tables go through the matrix and give the same answer", {
  to = rbind(c(1,2,3),c(2,3,NA),c(3,NA,NA))
  prob = array(0,c(2,3,3))
  prob[1,,] = rbind(c(0.5,0.4,0.1),c(0.6,0.4,0),c(1,0,0))
  prob[2,,] = rbind(c(0.7,0.3,0),c(0.8,0.2,0),c(1,0,0))
  size = rate_table(surv=rbind(c(0.3,0.6,0.8),c(0.2,0.5,0.7)),to=to,prob=prob,frac_repro=c(0,0.5,1),
                    fec=c(0,20,60),fys=c(0.02,0.03))
  expect_null(rate_chain(size))
  expect_equal(lambda_from_rates(size),sapply(1:2,function(i) eig(size,i)),tolerance=1e-12)
  expect_equal(r0_from_rates(size),sapply(1:2,function(i) r0_eig(size,i)),tolerance=1e-12)
  expect_equal(r0_from_rates(size)<1,lambda_from_rates(size)<1)
  # two newborn classes
  two = rate_table(surv=c(0.5,0.6,0.9,0.85),to=c(3,4,3,4),frac_repro=c(0,0,1,0),fec=3,fys=0.3,
                   born_into=1:2,born_share=c(0.5,0.5),classes=c("jf","jm","af","am"))
  expect_equal(lambda_from_rates(two),eig(two,1),tolerance=1e-12)
  expect_equal(r0_from_rates(two),r0_eig(two,1),tolerance=1e-12)
  # a chain sent the long way round
  ch = rates_aas(data.frame(fys=0.4,js1=c(0.6,0.8),as=0.9,f=c(1,3),dur1=c(4,2.5)))
  gen = ch; gen$to[2,2] = 1L    # adults may return to class 1, with probability 0
  expect_null(rate_chain(gen))
  expect_equal(lambda_from_rates(gen),lambda_from_rates(ch),tolerance=1e-12)
  expect_equal(r0_from_rates(gen),r0_from_rates(ch),tolerance=1e-12)
})

test_that("edge cases", {
  # no reproduction: lambda is the largest self-loop, R0 is 0
  x = data.frame(fys=0.3,js1=0.7,as=c(0.9,0.95),f=0,dur1=3)
  expect_equal(lambda_from_rates(rates_unroll(x)),c(0.9,0.95))
  expect_equal(r0_from_rates(rates_unroll(x)),c(0,0))
  expect_equal(lambda_from_rates(rates_unroll(transform(x,old_age=20,max_age=20))),c(0,0))
  # breeders that never die
  im = rates_unroll(data.frame(fys=0.3,js1=0.7,as=1,f=1,dur1=3))
  expect_equal(r0_from_rates(im),Inf)
  expect_gt(lambda_from_rates(im),1)
  # juveniles that never mature
  rt = rate_table(surv=c(0,0.9),to=c(2,2),frac_repro=c(0,1),fec=2,fys=0.5)
  expect_equal(lambda_from_rates(rt),0.9)
  expect_equal(r0_from_rates(rt),0)
  # a self-loop above the root in a class past the last breeders
  post = rate_table(surv=c(0.5,0.5,0.99),to=cbind(c(2,2,3),c(NA,3,NA)),
                    prob=rbind(c(1,0),c(0.5,0.5),c(1,0)),frac_repro=c(0,1,0),fec=1,fys=0.5)
  expect_equal(lambda_from_rates(post),eig(post,1),tolerance=1e-12)
  expect_equal(lambda_from_rates(post),0.99)
  # subsetting, and input that is not a rate table
  g = rates_unroll(data.frame(fys=0.45,js1=c(0.70,0.75,0.80),as=0.96,f=1.5,dur1=c(10,9,8)))
  expect_equal(lambda_from_rates(g[2:3]),lambda_from_rates(g)[2:3])
  expect_error(lambda_from_rates(matrix(0,2,2)),"rate table")
  expect_error(r0_from_rates(matrix(0,2,2)),"rate table")
})
