# Rate tables ---------------------------------

# U and F parts of a matrix whose reproduction is all in the first row
split_top <- function(m){
  F = m*0; F[1,-1] = m[1,-1]    # [1,1] is staying in the first class
  list(U=m-F,F=F)
}

unroll_cases <- function(){
  s1 = gen_scen(0.45,0.75,0.96,1.5,9,FALSE)
  s7 = gen_scen(0.45,data.frame(mean=0.75,min=0.5),0.95,2.29,data.frame(dur=9,min=6,max=13),TRUE)
  list(
    fixed  = do_unroll(s1$fysurv,s1$jsurv,s1$asurv,s1$fec,s1$dur),
    ramp   = do_unroll(s7$fysurv,s7$jsurv,s7$asurv,s7$fec,s7$dur),
    senesc = do_unroll(0.45,data.frame(mean=0.75),data.frame(mean=0.96,old_age=40,max_age=60),1.5,data.frame(dur=9)),
    fectab = do_unroll(0.45,data.frame(mean=0.75),data.frame(mean=0.96),data.frame(age=c(10,25),fec=c(1,3)),data.frame(dur=9)),
    multi  = do_unroll(0.4,data.frame(mean=c(0.6,0.8)),data.frame(mean=0.9),2,data.frame(dur=c(2.5,4)))
  )
}

test_that("a rate table rebuilds do_unroll() matrices", {
  for(m in unroll_cases()){
    p = split_top(m)
    rt = rates_from_matrix(p$U,p$F)
    expect_s3_class(rt,"mpm_rates")
    expect_equal(unname(rate_matrix(rt)),unname(m),tolerance=1e-12)
    expect_equal(lambda_mpm(unname(rate_matrix(rt))),lambda_mpm(m),tolerance=1e-12)
    parts = rate_matrix(rt,parts=TRUE)
    expect_equal(unname(parts$U),unname(p$U),tolerance=1e-12)
    expect_equal(unname(parts$F),unname(p$F),tolerance=1e-12)
  }
})

test_that("a hand-built chain equals do_unroll() exactly", {
  fys = 0.45; js = 0.75; as = 0.96; f = 1.5; d = 9
  m = do_unroll(fys,data.frame(mean=js),data.frame(mean=as),f,data.frame(dur=d))
  C = d+1
  rt = rate_table(surv=c(rep(js,d),as), to=c(2:C,C), frac_repro=c(rep(0,d),1), fec=f, fys=fys,
                  classes=data.frame(name=paste0("age",1:C),age=1:C,stringsAsFactors=FALSE))
  expect_identical(unname(rate_matrix(rt)),unname(m))
})

test_that("a rate table rebuilds do_aas() matrices", {
  m = do_aas(0.45,data.frame(mean=c(0.6,0.75)),data.frame(mean=0.96),1.5,data.frame(dur=c(3,6)))
  p = split_top(m)
  rt = rates_from_matrix(p$U,p$F)
  expect_equal(ncol(rt$to),2)
  expect_equal(unname(rate_matrix(rt)),unname(m),tolerance=1e-12)

  # built by hand: stay or advance
  g = m[cbind(2:3,1:2)]/colSums(p$U)[1:2]
  rt2 = rate_table(surv=c(0.6,0.75,0.96), to=cbind(1:3,c(2,3,NA)),
                   prob=cbind(c(1-g,1),c(g,0)), frac_repro=c(0,0,1), fec=1.5, fys=0.45)
  expect_equal(unname(rate_matrix(rt2)),unname(m),tolerance=1e-12)
})

test_that("size classes with skipping and two sexes are held", {
  # four size classes per sex (synthetic values); growth can skip a class
  nm = c(paste0("F",1:4),paste0("M",1:4))
  sv = c(0.3,0.5,0.6,0.55, 0.3,0.45,0.55,0.5)
  g = list(c(0.5,0.4,0.1), c(0.3,0.5,0.2), c(0.6,0.4), 1)
  U = matrix(0,8,8,dimnames=list(nm,nm))
  for(b in c(0,4)) for(k in 1:4) U[b+k-1+seq_along(g[[k]]), b+k] = sv[b+k]*g[[k]]
  fert = c(0,40,120,300, 0,0,0,0)*0.02
  F = U*0
  F["F1",] = 0.55*fert; F["M1",] = 0.45*fert

  rt = rates_from_matrix(U,F)
  expect_equal(ncol(rt$to),3)
  expect_equal(rt$born_into,c(1L,5L))
  expect_equal(unname(rt$born_share[1,]),c(0.55,0.45))
  expect_equal(rate_matrix(rt),U+F,tolerance=1e-12)
  expect_equal(unname(rt$surv[1,]),sv)

  # the same, built directly
  to = rbind(c(1,2,3),c(2,3,4),c(3,4,NA),c(4,NA,NA))
  to = rbind(to,to+4)
  pr = rbind(g[[1]],g[[2]],c(g[[3]],0),c(1,0,0))
  rt2 = rate_table(sv,to,rbind(pr,pr),frac_repro=(fert>0)*1,fec=fert,born_into=c(1,5),
                   born_share=c(0.55,0.45),classes=nm)
  expect_equal(rate_matrix(rt2),U+F,tolerance=1e-12)
})

test_that("several rate sets are held and subset", {
  ms = lapply(c(0.7,0.75,0.8),function(js) do_unroll(0.45,data.frame(mean=js),data.frame(mean=0.96),1.5,data.frame(dur=9)))
  ps = lapply(ms,split_top)
  rt = rates_from_matrix(lapply(ps,`[[`,"U"),lapply(ps,`[[`,"F"))
  expect_equal(nrow(rt$surv),3)
  for(i in 1:3) expect_equal(unname(rate_matrix(rt,i)),unname(ms[[i]]),tolerance=1e-12)
  sub = rt[c(3,1)]
  expect_equal(nrow(sub$surv),2)
  expect_equal(unname(rate_matrix(sub,1)),unname(ms[[3]]),tolerance=1e-12)

  # first-year survival divided out, one value per rate set
  rt3 = rates_from_matrix(lapply(ps,`[[`,"U"),lapply(ps,`[[`,"F"),fys=0.45)
  expect_equal(unname(rt3$fec[2,10]),1.5,tolerance=1e-12)
  expect_equal(unname(rate_matrix(rt3,2)),unname(ms[[2]]),tolerance=1e-12)

  # values recycle over rate sets
  rt4 = rate_table(surv=rbind(c(0.5,0.9),c(0.6,0.9)),to=c(2,2),frac_repro=c(0,1),fec=2,fys=c(0.3,0.4))
  expect_equal(rate_matrix(rt4,2)[1,2],0.8)
  expect_output(print(rt4),"2 rate set")
})

test_that("invalid rate tables are refused", {
  expect_error(rate_table(c(0.5,1.2),to=c(2,2)),"surv")
  expect_error(rate_table(c(0.5,0.9),to=c(2,3)),"between 1 and 2")
  expect_error(rate_table(c(0.5,0.9),to=cbind(c(1,2),c(2,NA))),"prob")
  expect_error(rate_table(c(0.5,0.9),to=cbind(c(1,2),c(2,NA)),prob=cbind(c(0.5,1),c(0.4,0))),"sum to 1")
  expect_error(rate_table(c(0.5,0.9),to=cbind(c(1,2),c(2,NA)),prob=cbind(c(0.5,0.5),c(0.5,0.5))),"NA")
  expect_error(rate_table(c(0.5,0.9),to=cbind(c(1,2),c(1,NA)),prob=cbind(c(0.5,1),c(0.5,0))),"twice")
  expect_error(rate_table(c(0.5,0.9),to=c(2,2),fec=-1),"fec")
  expect_error(rate_table(c(0.5,0.9),to=c(2,2),born_into=c(1,2),born_share=c(0.5,0.4)),"born_share")
  expect_error(rate_table(rbind(c(0.5,0.9),c(0.5,0.9)),to=c(2,2),fys=c(0.1,0.2,0.3)),"rate sets")
  # the newborn class depends on the parent
  expect_error(rates_from_matrix(matrix(c(0,0.5,0,0.9),2),matrix(c(1,2,3,5),2)),"parent")
})

test_that("rates_from_matrix() divides out breeding share and asks for separate parts", {
  U = matrix(c(0.2,0.3,0, 0,0.5,0.2, 0,0,0.9),3,3)
  F = matrix(0,3,3); F[1,] = c(0,0.4,1.2)
  rt = rates_from_matrix(U,F,fys=0.4,frac_repro=c(0,0.5,1))
  expect_equal(unname(rt$fec[1,]),c(0,2,3))
  expect_equal(unname(rt$frac_repro[1,]),c(0,0.5,1))
  expect_equal(unname(rate_matrix(rt)),U+F,tolerance=1e-12)
  expect_error(rates_from_matrix(U,F,frac_repro=c(0,0,1)),"frac_repro")
  expect_error(rates_from_matrix(U+F),"separately")
})
