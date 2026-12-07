# Regression fixtures ---------------------------------
# Run from the package root:  devtools::load_all(); source("tests/testthat/fixtures/make_fixtures.R")
# Fixtures were built from commit beb5568 (main, before the exact-AAS work). Do not regenerate casually.

source("tests/testthat/helper-fixtures.R")
out = "tests/testthat/fixtures"

# Scenarios from MPM_tests_v0_3.R ---------------------------------

scens = list(
  scen1 = gen_scen(0.45, 0.75, 0.96, 1.5, 9, FALSE),
  scen2 = gen_scen(0.45, c(0.75,0.90), 0.96, 1.5, c(6,3), FALSE),
  scen3 = gen_scen(0.45, 0.75, 0.96, 1.5, data.frame(dur=9,min=6,max=13), FALSE),
  scen4 = gen_scen(0.45, c(0.6,0.8), 0.96, 1.5, data.frame(dur=c(4,3),min=c(2,2),max=c(5,5)), FALSE),
  scen5 = gen_scen(0.45, data.frame(mean=0.75,min=0.5), 0.95, 2.29, 9, TRUE),
  scen6 = gen_scen(0.45, data.frame(mean=c(0.5,0.8),min=c(0.25,0.65)), 0.95, 2.29, c(3,4), FALSE),
  scen7 = gen_scen(0.45, data.frame(mean=0.75,min=0.5), 0.95, 2.29, data.frame(dur=9,min=6,max=13), TRUE),
  scen8 = gen_scen(0.45, data.frame(mean=c(0.6,0.8),min=c(0.3,0.6)), 0.95, 2.29,
                   data.frame(dur=c(3,5),min=c(1,3),max=c(3,8)), FALSE),
  scen9 = gen_scen(0.45, c(0.6,0.8), 0.95, 2.29, data.frame(dur=c(3,5),min=c(1,3),max=c(3,8)), TRUE),
  scen10 = gen_scen(0.45, 0.75, data.frame(mean=0.96,old_age=80,max_age=100), 1.5, 9, FALSE),
  scen11 = gen_scen(0.45, data.frame(mean=0.75,min=0.5), data.frame(mean=0.96,old_age=80,max_age=100),
                    2.29, data.frame(dur=9,min=6,max=13), TRUE)
)

funs = list(do_unroll=do_unroll, do_aas=do_aas, do_fas=do_fas)
res = lapply(funs, function(fun) lapply(scens, function(sc){
  m = run_scen(fun,sc)
  list(mat=m, lam=lam_or_na(m))
}))
saveRDS(list(scens=scens, res=res), file.path(out,"scenarios.rds"))

# do_unroll() errored on these at beb5568; built after the any()/&& fix
ms = paste0("scen",c(2,4,6,8,9))
saveRDS(lapply(scens[ms], function(sc){
  m = run_scen(do_unroll,sc)
  list(mat=m, lam=lam_or_na(m))
}), file.path(out,"scenarios_multistage.rds"))

# Tortoise-like grid for do_unroll() ---------------------------------

grid = expand.grid(Sj=c(0.70,0.75,0.80,0.85), Sa=c(0.95,0.97,0.99), dur=6:23,
                   fec=c(0.2,0.85,2,5,15))
one = function(i,maxage){
  g = grid[i,]
  as = if(maxage) data.frame(mean=g$Sa,old_age=120,max_age=120) else g$Sa
  sc = gen_scen(0.13, g$Sj, as, g$fec, g$dur, FALSE)
  m = do_unroll(sc$fysurv,sc$jsurv,sc$asurv,sc$fec,sc$dur)
  list(parts=leslie_parts(m), lam=popbio::lambda(m), exact=identical(m,leslie_build(leslie_parts(m))))
}
max120 = lapply(seq_len(nrow(grid)), one, maxage=TRUE)
base = lapply(seq_len(nrow(grid)), one, maxage=FALSE)
stopifnot(all(sapply(max120,`[[`,"exact")), all(sapply(base,`[[`,"exact")))

saveRDS(list(grid=grid,
             max120=list(parts=lapply(max120,`[[`,"parts"), lam=sapply(max120,`[[`,"lam")),
             base=list(parts=lapply(base,`[[`,"parts"), lam=sapply(base,`[[`,"lam"))),
        file.path(out,"tortoise_grid.rds"), compress="xz")
