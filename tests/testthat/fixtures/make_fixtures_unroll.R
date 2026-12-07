# Extra do_unroll() fixtures ---------------------------------
# Run from the package root:  devtools::load_all(); source("tests/testthat/fixtures/make_fixtures_unroll.R")
# Built from commit 8b76508, before the Task 3 bug fixes and rewrite. Do not regenerate casually.

source("tests/testthat/helper-fixtures.R")
sen = data.frame(mean=0.96,old_age=30,max_age=40)

scens = list(
  fix3      = gen_scen(0.45, c(0.5,0.7,0.9), 0.96, 1.5, c(2,4,3), FALSE),
  ramp3     = gen_scen(0.45, data.frame(mean=c(0.5,0.7,0.85),min=c(0.3,0.6,0.8)), 0.95, 2.29, c(2,4,3), FALSE),
  ramp3na   = gen_scen(0.45, c(0.5,0.7,0.85), 0.95, 2.29, c(2,4,3), TRUE),
  ramp4     = gen_scen(0.45, data.frame(mean=c(0.4,0.6,0.75,0.85),min=c(0.3,0.5,0.7,0.8)), 0.95, 2.29, c(2,3,2,4), FALSE),
  var3      = gen_scen(0.45, c(0.5,0.7,0.9), 0.96, 1.5, data.frame(dur=c(2,4,3),min=c(1,2,2),max=c(3,6,5)), FALSE),
  var3ramp  = gen_scen(0.45, data.frame(mean=c(0.5,0.7,0.85),min=c(0.3,0.6,0.8)), 0.95, 2.29,
                       data.frame(dur=c(2,4,3),min=c(1,2,2),max=c(3,6,5)), FALSE),
  nonint1   = gen_scen(0.45, 0.75, 0.96, 1.5, 4.5, FALSE),
  nonint1r  = gen_scen(0.45, data.frame(mean=0.75,min=0.5), 0.95, 2.29, 4.5, FALSE),
  mixed2    = gen_scen(0.45, c(0.6,0.8), 0.96, 1.5, c(3,4.5), FALSE),
  nonint2   = gen_scen(0.45, c(0.6,0.8), 0.96, 1.5, c(2.5,4.5), FALSE),
  minmax2   = gen_scen(0.45, c(0.6,0.8), 0.96, 1.5, data.frame(dur=c(3,5),min=c(3,3),max=c(3,8)), FALSE),
  sen2      = gen_scen(0.45, c(0.6,0.8), sen, 1.5, c(3,4), FALSE),
  sen2var   = gen_scen(0.45, c(0.6,0.8), sen, 1.5, data.frame(dur=c(4,3),min=c(2,2),max=c(5,5)), FALSE),
  sen1hard  = gen_scen(0.45, 0.75, data.frame(mean=0.96,old_age=40,max_age=40), 1.5, data.frame(dur=9,min=6,max=13), FALSE),
  dur1      = gen_scen(0.45, 0.75, 0.96, 1.5, 1, FALSE),
  dur1sen   = gen_scen(0.45, 0.75, sen, 1.5, 1, FALSE)
)

res = lapply(scens, function(sc){
  w = character(0)
  m = withCallingHandlers(
    tryCatch(do_unroll(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur), error=function(e) conditionMessage(e)),
    warning=function(x){ w <<- c(w,conditionMessage(x)); invokeRestart("muffleWarning") })
  list(mat=m, lam=lam_or_na(m), warn=w)
})
saveRDS(list(scens=scens, res=res), "tests/testthat/fixtures/unroll_extra.rds")

# unroll_extra_fixed.rds: the same call for ramp3, ramp3na, ramp4, var3ramp, mixed2, minmax2 and dur1,
# rerun after the bug fixes (ramp start age, min = max duration, one-year juvenile stage)

# unroll_extra_ramp.rds: nonint1r rerun after the Task 6 change to ramps on stages of non-integer
# duration (the ramp now covers the ages start <= age < start + mean duration)
