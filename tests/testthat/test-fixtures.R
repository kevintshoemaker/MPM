# Regression fixtures ---------------------------------
# built from commit beb5568 by fixtures/make_fixtures.R

tol = 1e-12

# variable-duration fixtures came from the Rsolnp optimiser, which stopped short of the exact optimum
vtol <- function(sc) if(ncol(sc$dur)>1) 5e-6 else tol

test_that("scenario matrices match the fixtures", {
  fx = readRDS(fixture_path("scenarios.rds"))
  # do_aas fixtures came from the old loop, now do_aas_iter(); do_aas() is compared in test-do_aas.R
  funs = list(do_unroll=do_unroll, do_aas=do_aas_iter, do_fas=do_fas)
  for(fn in names(funs)) for(sn in names(fx$scens)){
    old = fx$res[[fn]][[sn]]
    if(!is.matrix(old$mat)) next
    new = run_scen(funs[[fn]], fx$scens[[sn]])
    tl = if(fn=="do_unroll") vtol(fx$scens[[sn]]) else tol
    expect_equal(new, old$mat, tolerance=tl, info=paste(fn,sn))
    expect_equal(lam_or_na(new), old$lam, tolerance=tl, info=paste(fn,sn))
  }
})

# do_unroll() errored on these at beb5568 (vector condition); fixtures built after the fix
test_that("multi-stage do_unroll() scenarios match the fixtures", {
  fx = readRDS(fixture_path("scenarios.rds"))
  ms = readRDS(fixture_path("scenarios_multistage.rds"))
  err = names(which(!sapply(fx$res$do_unroll, function(x) is.matrix(x$mat))))
  expect_setequal(err, names(ms))
  # scen8 and scen9 ask for mean 3 on 1-3, which the old optimiser answered with mean 2.88
  for(sn in setdiff(names(ms),c("scen8","scen9"))){
    new = run_scen(do_unroll, fx$scens[[sn]])
    expect_equal(new, ms[[sn]]$mat, tolerance=vtol(fx$scens[[sn]]), info=sn)
    expect_equal(lam_or_na(new), ms[[sn]]$lam, tolerance=vtol(fx$scens[[sn]]), info=sn)
  }
})

# unroll_extra.rds is from 8b76508; scenarios changed by the Task 3 bug fixes are in unroll_extra_fixed.rds,
# and the one changed by the Task 6 ramp rule (nonint1r) is in unroll_extra_ramp.rds
test_that("extra do_unroll() scenarios match the fixtures", {
  fx = readRDS(fixture_path("unroll_extra.rds"))
  fixed = readRDS(fixture_path("unroll_extra_fixed.rds"))
  expect_setequal(names(fixed), c("ramp3","ramp3na","ramp4","var3ramp","mixed2","minmax2","dur1"))
  fixed = c(fixed, readRDS(fixture_path("unroll_extra_ramp.rds")))
  for(sn in names(fx$scens)){
    old = if(sn %in% names(fixed)) fixed[[sn]] else fx$res[[sn]]
    new = expect_no_warning(run_scen_w(do_unroll, fx$scens[[sn]]))
    expect_equal(new, old$mat, tolerance=vtol(fx$scens[[sn]]), info=sn)
  }
})

test_that("tortoise grid matches the fixtures", {
  fx = readRDS(fixture_path("tortoise_grid.rds"))
  one = function(i,maxage){
    g = fx$grid[i,]
    as = if(maxage) data.frame(mean=g$Sa,old_age=120,max_age=120) else g$Sa
    sc = gen_scen(0.13, g$Sj, as, g$fec, g$dur, FALSE)
    do_unroll(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur)
  }
  dmax = function(maxage,parts) max(sapply(seq_len(nrow(fx$grid)), function(i)
    max(abs(one(i,maxage) - leslie_build(parts[[i]])))))
  expect_lt(dmax(TRUE, fx$max120$parts), tol)
  expect_lt(dmax(FALSE, fx$base$parts), tol)
  ii = seq(1, nrow(fx$grid), by=20)
  expect_equal(sapply(ii, function(i) popbio::lambda(one(i,TRUE))), fx$max120$lam[ii], tolerance=tol)
  expect_equal(sapply(ii, function(i) popbio::lambda(one(i,FALSE))), fx$base$lam[ii], tolerance=tol)
})

# Independent reference values ---------------------------------

test_that("do_unroll() reproduces the reference table", {
  ref = function(as){
    sc = gen_scen(0.13, 0.75, as, 0.85, 17, FALSE)
    do_unroll(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur)
  }
  expect_equal(popbio::lambda(ref(data.frame(mean=0.97,old_age=120,max_age=120))), 0.946873, tolerance=1e-6)
  expect_equal(popbio::lambda(ref(0.97)), 0.971361, tolerance=1e-6)
  sc = gen_scen(0.45, 0.75, 0.96, 1.5, 9, FALSE)
  expect_equal(popbio::lambda(do_unroll(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur)), 1.00741988, tolerance=1e-8)
})

test_that("do_unroll() reproduces the tortoise paper's cached lambdas", {
  f = "E:/Dropbox/GopherTortoise/Analysis/PVA_simple_demography/submission_bundle_v2/cache/data_lambdas.rds"
  skip_if_not(file.exists(f), "paper cache not on this machine")
  d = readRDS(f)$data
  d = d[seq(1, nrow(d), length.out=150),]
  lam = function(i,maxage){
    as = if(maxage) data.frame(mean=d$Sa[i],old_age=120,max_age=120) else d$Sa[i]
    sc = gen_scen(0.13, d$Sj[i], as, d$fec[i], d$ma[i]-1, FALSE)
    popbio::lambda(do_unroll(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur))
  }
  expect_equal(sapply(seq_len(nrow(d)), lam, maxage=FALSE), d$lam_base, tolerance=1e-10)
  expect_equal(sapply(seq_len(nrow(d)), lam, maxage=TRUE), d$lam_max120, tolerance=1e-10)
})
