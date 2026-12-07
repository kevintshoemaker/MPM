unroll <- function(fys,js,as,f,dur){
  sc = gen_scen(fys,js,as,f,dur,FALSE)
  do_unroll(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur)
}
max120 <- function(a) data.frame(mean=a,old_age=120,max_age=120)

test_that("lambda_mpm() matches popbio::lambda() on the scenario fixtures", {
  fx = readRDS(fixture_path("scenarios.rds"))
  ms = readRDS(fixture_path("scenarios_multistage.rds"))
  res = c(fx$res$do_unroll[setdiff(names(fx$scens),names(ms))], ms)
  for(sn in names(res)) expect_equal(lambda_mpm(res[[sn]]$mat), res[[sn]]$lam, tolerance=1e-10, info=sn)
})

test_that("lambda_mpm() matches popbio::lambda() on the tortoise grid", {
  fx = readRDS(fixture_path("tortoise_grid.rds"))
  expect_equal(sapply(fx$max120$parts, function(p) lambda_mpm(leslie_build(p))), fx$max120$lam, tolerance=1e-10)
  expect_equal(sapply(fx$base$parts, function(p) lambda_mpm(leslie_build(p))), fx$base$lam, tolerance=1e-10)
})

test_that("lambda_mpm() and r0_mpm() reproduce the reference table", {
  m120 = unroll(0.13,0.75,max120(0.97),0.85,17)
  mb = unroll(0.13,0.75,0.97,0.85,17)
  expect_equal(lambda_mpm(m120), 0.946873, tolerance=1e-6)
  expect_equal(lambda_mpm(mb), 0.971361, tolerance=1e-6)
  expect_equal(r0_mpm(m120), 0.026486, tolerance=2e-5)
  expect_equal(r0_mpm(mb), 0.027687, tolerance=2e-5)
  expect_equal(1/r0_mpm(m120), 37.8, tolerance=2e-3)
  expect_equal(lambda_mpm(unroll(0.45,0.75,0.96,1.5,9)), 1.00741988, tolerance=1e-8)
})

test_that("r0_mpm() matches the closed forms", {
  # R0 = F prod(s^t) (1 - a^(A-N)) / (1-a);  no maximum age: F prod(s^t) / (1-a)
  F = 0.85*0.13; N = 17; a = 0.97
  expect_equal(r0_mpm(unroll(0.13,0.75,max120(a),0.85,N)), F*0.75^N*(1-a^(120-N))/(1-a), tolerance=1e-12)
  expect_equal(r0_mpm(unroll(0.13,0.75,a,0.85,N)), F*0.75^N/(1-a), tolerance=1e-12)
  expect_equal(r0_mpm(unroll(0.45,c(0.5,0.8),0.9,2,c(3,4))), 2*0.45*0.5^3*0.8^4/(1-0.9), tolerance=1e-12)
})

test_that("R0 < 1 exactly when lambda < 1", {
  fx = readRDS(fixture_path("tortoise_grid.rds"))
  for(parts in list(fx$max120$parts, fx$base$parts)){
    r0 = sapply(parts, function(p) r0_mpm(leslie_build(p)))
    lam = sapply(parts, function(p) lambda_mpm(leslie_build(p)))
    expect_identical(r0<1, lam<1)
  }
})

test_that("edge cases are handled", {
  expect_equal(lambda_mpm(unroll(0.45,0.75,0.96,0,9)), 0.96)
  expect_equal(r0_mpm(unroll(0.45,0.75,0.96,0,9)), 0)
  expect_equal(lambda_mpm(unroll(0.45,0.75,max120(0.96),0,9)), 0)
  expect_equal(r0_mpm(unroll(0.45,0.75,1,1.5,9)), Inf)
  m = unroll(0.45,0.75,0,20,3)
  expect_equal(lambda_mpm(m), (20*0.45*0.75^3)^(1/4), tolerance=1e-12)
  m = unroll(0.5,0.9,0.999,1e-12,5)
  expect_equal(lambda_mpm(m), popbio::lambda(m), tolerance=1e-10)
})

test_that("matrices that are not age-based are rejected", {
  sc = gen_scen(0.45,0.75,0.96,1.5,9,FALSE)
  expect_error(lambda_mpm(do_aas(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur)), "do_unroll")
  expect_error(r0_mpm(do_aas(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur)), "do_unroll")
  expect_error(lambda_mpm(1:4), "square")
})
