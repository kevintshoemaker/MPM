aas <- function(fun,fys,js,as,f,dur){
  sc = gen_scen(fys,js,as,f,dur,FALSE)
  fun(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur)
}

# lambda^N (lambda - a) - F prod(s^t)
el_resid <- function(lam,fys,js,a,f,dur) lam^sum(dur)*(lam-a) - f*fys*prod(js^dur)

test_that("do_aas() matches the old iterative solver over a grid", {
  grid = expand.grid(s=c(0.5,0.7,0.9), a=c(0.8,0.9,0.96), f=c(0.5,1.5,5), dur=c(2,5,9))
  d = sapply(seq_len(nrow(grid)), function(i){
    g = grid[i,]
    max(abs(aas(do_aas,0.45,g$s,g$a,g$f,g$dur) - aas(do_aas_iter,0.45,g$s,g$a,g$f,g$dur)))
  })
  expect_lt(max(d), 1e-5)
})

test_that("do_aas() matches the scenario fixtures from the old solver", {
  fx = readRDS(fixture_path("scenarios.rds"))
  for(sn in names(fx$scens)){
    new = run_scen(do_aas, fx$scens[[sn]])
    expect_equal(new, fx$res$do_aas[[sn]]$mat, tolerance=1e-5, info=sn)
  }
})

test_that("do_aas() and do_unroll() give the same lambda for fixed durations", {
  cases = list(
    list(js=0.75, dur=9),
    list(js=c(0.75,0.90), dur=c(6,3)),
    list(js=c(0.5,0.7,0.9), dur=c(2,4,3))
  )
  for(k in cases){
    la = popbio::lambda(aas(do_aas,0.45,k$js,0.96,1.5,k$dur))
    lu = popbio::lambda(aas(do_unroll,0.45,k$js,0.96,1.5,k$dur))
    expect_equal(la, lu, tolerance=1e-10)
    expect_lt(abs(el_resid(la,0.45,k$js,0.96,1.5,k$dur)), 1e-10)
  }
  expect_equal(popbio::lambda(aas(do_aas,0.45,0.75,0.96,1.5,9)), 1.00741988, tolerance=1e-8)
})

test_that("gamma_aas() returns 1/t at the tie", {
  expect_equal(gamma_aas(0.9,0.9,4), 1/4)
  expect_equal(gamma_aas(0.9,0.9*(1+1e-6),4), 1/4, tolerance=1e-5)
})

test_that("f = 0 with juvenile survival equal to adult survival hits the tie", {
  m = aas(do_aas,0.45,0.9,0.9,0,4)
  expect_equal(m, matrix(c(0.9*3/4, 0.9/4, 0, 0.9), 2, 2))
  expect_equal(popbio::lambda(m), 0.9)
})

test_that("a = 0 is handled", {
  m = aas(do_aas,0.45,0.75,0,20,3)
  lam = (20*0.45*0.75^3)^(1/4)
  expect_equal(popbio::lambda(m), lam, tolerance=1e-10)
})

test_that("non-integer durations are handled", {
  m = aas(do_aas,0.45,0.75,0.96,1.5,4.5)
  expect_true(all(is.finite(m)))
  expect_lt(abs(el_resid(popbio::lambda(m),0.45,0.75,0.96,1.5,4.5)), 1e-10)
})

test_that("an input on which the old loop did not converge is solved", {
  expect_warning(aas(do_aas_iter,0.919,0.795,0.733,2.57,22), "did not converge")
  m = aas(do_aas,0.919,0.795,0.733,2.57,22)
  lam = popbio::lambda(m)
  expect_equal(lam, 0.897, tolerance=1e-3)
  expect_lt(abs(el_resid(lam,0.919,0.795,0.733,2.57,22)), 1e-10)
})

test_that("do_aas() and do_fas() warn when senescence is supplied", {
  as = data.frame(mean=0.96,old_age=80,max_age=100)
  expect_warning(aas(do_aas,0.45,0.75,as,1.5,9), "senescence")
  expect_warning(suppressWarnings(aas(do_fas,0.45,0.75,as,1.5,9), classes="none"), "senescence") |>
    suppressWarnings()
})
