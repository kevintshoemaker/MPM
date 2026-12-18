# Vectorised AAS builder ---------------------------------

aas_one <- function(d,i) do_aas(d$fys[i],data.frame(mean=unlist(d[i,grep("^js",names(d))])),
                                data.frame(mean=d$as[i]),d$f[i],data.frame(dur=unlist(d[i,grep("^dur",names(d))])))

test_that("each rate set equals do_aas(): the tortoise grid", {
  g = expand.grid(fys=0.13,js1=seq(0.70,0.85,0.05),as=c(0.95,0.97,0.99),f=c(0.2,0.85,2,5,15),dur1=6:23)
  rt = rates_aas(g)
  expect_equal(nrow(rt$surv),nrow(g))
  worst = 0
  for(i in seq_len(nrow(g))) worst = max(worst,abs(rate_matrix(rt,i)-aas_one(g,i)))
  expect_lt(worst,1e-12)
  lam = sapply(seq_len(nrow(g)),function(i) lambda_aas(g$js1[i],g$as[i],g$f[i]*g$fys[i],g$dur1[i]))
  expect_equal(rt$lambda_ref,lam,tolerance=1e-13)
})

test_that("each rate set equals do_aas(): several stages, non-integer durations", {
  set.seed(4)
  n = 300
  g = data.frame(fys=runif(n,0.05,0.9),js1=runif(n,0.2,0.95),js2=runif(n,0.3,0.98),js3=runif(n,0.3,0.98),
                 as=runif(n,0.3,0.99),f=runif(n,0,8),dur1=runif(n,1,6),dur2=sample(1:8,n,TRUE),dur3=runif(n,1,4))
  rt = rates_aas(g)
  worst = 0
  for(i in 1:n) worst = max(worst,abs(rate_matrix(rt,i)-aas_one(g,i)))
  expect_lt(worst,1e-12)
  expect_equal(rt$classes$name,c("juv1","juv2","juv3","adult"))
})

test_that("it matches the tortoise model's do_aas_exact_vec()", {
  set.seed(7)
  n = 5000
  js = runif(n,0.5,0.95); as = runif(n,0.85,0.99); f = runif(n,0.01,3); t = sample(6:23,n,TRUE)
  old = do_aas_exact_vec(js,as,f,t)
  rt = rates_aas(data.frame(fys=1,js1=js,as=as,f=f,dur1=t))
  expect_equal(rt$lambda_ref,old$lambda,tolerance=1e-10)
  expect_equal(unname(rt$surv[,1]*rt$prob[,1,1]),old$stay,tolerance=1e-10)
  expect_equal(unname(rt$surv[,1]*rt$prob[,1,2]),old$mature,tolerance=1e-10)
  expect_equal(unname(rt$fec[,2]),old$fec)
  expect_equal(unname(rt$surv[,2]),old$adsurv)
})

test_that("fractions moving on come from the expected rates", {
  ref = data.frame(fys=0.13,js1=0.75,as=0.97,f=0.85,dur1=17)
  yr = data.frame(fys=c(0.10,0.13,0.2),js1=c(0.70,0.75,0.80),as=c(0.95,0.97,0.98),f=c(0.5,0.85,1.2),dur1=17)
  base = rates_aas(ref)
  rt = rates_aas(yr,ref)
  expect_equal(rt$lambda_ref,rep(base$lambda_ref,3))
  for(i in 1:3) expect_equal(rt$prob[i,,],base$prob[1,,])
  expect_equal(unname(rt$surv[,1]),yr$js1)
  expect_equal(unname(rt$fec[,2]),yr$f)
  expect_equal(rt$fys[,1],yr$fys)
  expect_equal(rate_matrix(rt,2),rate_matrix(base))
  expect_identical(rates_aas(yr,yr)$prob,rates_aas(yr)$prob)
  # one row of expected rates per year
  rt2 = rates_aas(yr,transform(yr,js1=0.75))
  expect_equal(unname(rt2$surv[,1]),yr$js1)
  expect_false(isTRUE(all.equal(rt2$prob[1,,],rt2$prob[3,,])))
})

test_that("edge cases", {
  z = rates_aas(data.frame(fys=0.5,js1=0.8,as=0.9,f=0,dur1=4))
  expect_equal(z$lambda_ref,0.9)
  expect_equal(unname(rate_matrix(z)),unname(do_aas(0.5,data.frame(mean=0.8),data.frame(mean=0.9),0,data.frame(dur=4))))
  dead = rates_aas(data.frame(fys=0.5,js1=0.8,as=0,f=0,dur1=4))
  expect_equal(unname(dead$prob[1,1,2]),0.25)
  expect_warning(rates_aas(data.frame(fys=0.5,js1=0.8,js1_min=0.5,as=0.9,f=1,dur1=4,max_age=50)),"ignored: js1_min, max_age")
  expect_error(rates_aas(data.frame(fys=0.5,js1=0.8,as=0.9,dur1=4)),"lacks column")
  expect_error(rates_aas(data.frame(fys=0.5,js1=0.8,js2=0.8,as=0.9,f=1,dur1=4)),"matching")
  expect_error(rates_aas(data.frame(fys=0.5,js1=1.2,as=0.9,f=1,dur1=4)),"js out of range")
  expect_error(rates_aas(data.frame(fys=0.5,js1=0.8,as=0.9,f=1,dur1=0)),"dur out of range")
  expect_error(rates_aas(data.frame(fys=0.5,js1=0.8,as=0.9,f=1,dur1=4),data.frame(fys=0.5,js1=0.8,as=0.9,f=1,dur1=c(4,5))),"ref")
  expect_error(rates_aas(c(0.5,0.8)),"data frame")
})
