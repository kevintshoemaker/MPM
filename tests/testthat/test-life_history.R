lh_mats <- function(){
  sen = data.frame(mean=0.96,old_age=30,max_age=40)
  sc = list(
    fixed = gen_scen(0.45, 0.75, 0.96, 1.5, 9, FALSE),
    hard  = gen_scen(0.13, 0.75, data.frame(mean=0.97,old_age=120,max_age=120), 0.85, 17, FALSE),
    sen   = gen_scen(0.45, c(0.6,0.8), sen, 1.5, c(3,4), FALSE),
    vramp = gen_scen(0.45, data.frame(mean=0.75,min=0.5), 0.95, 2.29, data.frame(dur=9,min=6,max=13), TRUE),
    decl  = gen_scen(0.13, 0.75, 0.97, 0.85, 17, FALSE)
  )
  lapply(sc, function(s) do_unroll(s$fysurv,s$jsurv,s$asurv,s$fec,s$dur))
}

test_that("stable age distribution and reproductive values are the eigenvectors", {
  for(m in lh_mats()){
    e = eigen(m); i = which.max(Re(e$values))
    w = abs(Re(e$vectors[,i]))
    expect_equal(stable_age_mpm(m), w/sum(w), tolerance=1e-8)
    v = abs(Re(eigen(t(m))$vectors[,which.max(Re(eigen(t(m))$values))]))
    expect_equal(repro_value_mpm(m), v/v[1], tolerance=1e-8)
  }
})

test_that("generation time matches a long direct sum", {
  for(m in lh_mats()){
    n = nrow(m); a = m[n,n]; lam = lambda_mpm(m)
    l = c(1,cumprod(m[cbind(2:n,1:(n-1))])); mx = m[1,]
    if(a>0){ k = 1:1e5; l = c(l, l[n]*a^k); mx = c(mx, rep(mx[n],1e5)) }
    x = seq_along(l)
    expect_equal(gen_time_mpm(m), sum((x*mx*exp(log(l)-x*log(lam)))[l>0]), tolerance=1e-8)
    expect_equal(gen_time_mpm(m,"cohort"), sum(x*l*mx)/sum(l*mx), tolerance=1e-8)
    expect_equal(life_expect_mpm(m), sum(l)-0.5, tolerance=1e-8)
  }
})

test_that("generation time orders as expected around lambda = 1", {
  m = lh_mats()
  expect_gt(gen_time_mpm(m$decl), gen_time_mpm(m$decl,"cohort"))    # declining
  expect_lt(gen_time_mpm(m$fixed), gen_time_mpm(m$fixed,"cohort"))  # growing
  mid = log(r0_mpm(m$decl))/log(lambda_mpm(m$decl))
  expect_true(mid > gen_time_mpm(m$decl,"cohort") && mid < gen_time_mpm(m$decl))
})

test_that("closed forms hold for one juvenile stage and no maximum age", {
  m = lh_mats()$fixed
  expect_equal(gen_time_mpm(m,"cohort"), 10 + 0.96/0.04)   # first breeding at 10, then a/(1-a)
  expect_equal(life_expect_mpm(m), sum(0.75^(0:8)) + 0.75^9/0.04 - 0.5)
})

test_that("life-history functions handle no reproduction and reject stage matrices", {
  s = gen_scen(0.45, 0.75, 0.96, 0, 9, FALSE)
  m = do_unroll(s$fysurv,s$jsurv,s$asurv,s$fec,s$dur)
  expect_true(is.na(gen_time_mpm(m)))
  expect_equal(repro_value_mpm(m), numeric(10))
  expect_equal(stable_age_mpm(m), c(rep(0,9),1))
  s = gen_scen(0.45, 0.75, 0.96, 1.5, 9, FALSE)
  expect_error(gen_time_mpm(do_aas(s$fysurv,s$jsurv,s$asurv,s$fec,s$dur)), "do_unroll")
})
