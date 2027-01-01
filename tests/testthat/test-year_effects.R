test_that("year_effects(): shape, standard normal values, correlation among effects", {
  set.seed(1)
  z = year_effects(40,pops=5000,effects=c("surv","repro","grow"),cor=0.6)
  expect_s3_class(z,"mpm_year_effects"); expect_length(z,40)
  expect_equal(dim(z[[7]]),c(5000L,3L)); expect_equal(names(z[[7]]),c("surv","repro","grow"))
  a = do.call(rbind,unclass(z))
  expect_equal(unname(colMeans(a)),rep(0,3),tolerance=0.01); expect_equal(unname(apply(a,2,sd)),rep(1,3),tolerance=0.01)
  expect_equal(unname(cor(a)[upper.tri(diag(3))]),rep(0.6,3),tolerance=0.01)
  expect_lt(abs(cor(z[[1]]$surv,z[[2]]$surv)),0.05)          # years independent
  expect_lt(abs(cor(z[[1]]$surv[-1],z[[1]]$surv[-5000])),0.05)   # populations independent
  m = rbind(c(1,0.8,-0.3),c(0.8,1,0),c(-0.3,0,1))
  b = do.call(rbind,unclass(year_effects(40,5000,c("a","b","c"),cor=m)))
  expect_equal(unname(cor(b)),m,tolerance=0.02)
  expect_output(print(z),"40 year\\(s\\), 5000 population\\(s\\)")
  one = year_effects(3); expect_equal(dim(one[[1]]),c(1L,1L)); expect_equal(names(one[[1]]),"year")
  expect_equal(rownames(year_effects(2,pops=c("lake","creek"))[[2]]),c("lake","creek"))
})

test_that("year_effects(): correlation in time", {
  set.seed(2)
  z = year_effects(30,pops=20000,effects=c("a","b"),cor=0.5,ar=c(0.7,0))
  a = sapply(unclass(z),function(d) d$a); b = sapply(unclass(z),function(d) d$b)
  expect_equal(apply(a,2,sd),rep(1,30),tolerance=0.03)       # stationary from the first year
  expect_equal(cor(a[,10],a[,11]),0.7,tolerance=0.03); expect_equal(cor(a[,10],a[,12]),0.49,tolerance=0.05)
  expect_lt(abs(cor(b[,10],b[,11])),0.03)
  # cor = 0.5 of the new parts; effects: 0.5 sqrt((1-0.49)(1-0)) / (1-0)
  expect_equal(cor(a[,20],b[,20]),0.5*sqrt(0.51),tolerance=0.05)
  same = year_effects(30,20000,c("a","b"),cor=0.5,ar=0.6)
  expect_equal(cor(same[[25]]$a,same[[25]]$b),0.5,tolerance=0.04)
})

test_that("year_effects(): correlation among populations and groups", {
  set.seed(3)
  z = year_effects(4000,pops=6,effects="e",pop_cor=0.4,groups=c(1,1,1,2,2,3))
  m = cor(t(sapply(unclass(z),function(d) d$e)))
  same = outer(c(1,1,1,2,2,3),c(1,1,1,2,2,3),"==")
  expect_equal(m[same & upper.tri(m)],rep(0.4,4),tolerance=0.1)
  expect_lt(max(abs(m[!same])),0.07)
  all1 = year_effects(5,pops=4,pop_cor=1)
  expect_equal(all1[[3]]$year,rep(all1[[3]]$year[1],4))      # the same years everywhere
  expect_equal(diff(range(year_effects(5,pops=4,pop_cor=1,groups=c(1,1,2,2))[[2]]$year[1:2])),0)
  pm = rbind(c(1,0.9,0),c(0.9,1,0.2),c(0,0.2,1))
  zm = year_effects(6000,pops=3,effects=c("a","b"),cor=0.5,pop_cor=pm)
  expect_equal(cor(t(sapply(unclass(zm),function(d) d$a))),pm,tolerance=0.1,ignore_attr=TRUE)
  expect_equal(cor(sapply(unclass(zm),function(d) d$a[1]),sapply(unclass(zm),function(d) d$b[2])),0.5*0.9,tolerance=0.1)
})

test_that("year_effects(): inputs are checked", {
  expect_error(year_effects(0),"whole number")
  expect_error(year_effects(5,pops=2.5),"number of populations")
  expect_error(year_effects(5,effects=c("a","a")),"distinct names")
  expect_error(year_effects(5,effects="my effect"),"distinct names")
  expect_error(year_effects(5,effects=c("a","b"),cor=diag(3)),"one row per effect")
  expect_error(year_effects(5,effects=c("a","b","c"),cor=rbind(c(1,0.9,-0.9),c(0.9,1,0.9),c(-0.9,0.9,1))),"not a possible correlation matrix")
  expect_error(year_effects(5,effects=c("a","b"),cor=1.2),"correlation matrix")
  expect_error(year_effects(5,ar=1),"between -1 and 1")
  expect_error(year_effects(5,pops=3,pop_cor=1.5),"between 0 and 1")
  expect_error(year_effects(5,pops=3,groups=1:2),"one value per population")
  expect_error(year_effects(5,pops=3,pop_cor=diag(3),groups=1:3),"not both")
  expect_error(year_effects(5,pops=3,pop_cor=diag(2)),"one row per population")
})

test_that("the mapping functions give the mean and spread asked for", {
  set.seed(4); z = rnorm(2e5)
  for(p in list(c(0.75,0.08),c(0.96,0.02),c(0.1,0.25),c(0.5,0.45))){
    s = vary_beta(z,p[1],p[2])
    expect_true(all(s>=0 & s<=1)); expect_equal(mean(s),p[1],tolerance=0.01); expect_equal(sd(s),p[2],tolerance=0.02)
  }
  for(p in list(c(1.5,0.5),c(40,60),c(0.2,0.01))){
    l = vary_lnorm(z,p[1],p[2]); g = vary_gamma(z,p[1],p[2])
    expect_true(all(l>0) && all(g>=0))
    expect_equal(mean(l),p[1],tolerance=0.03); expect_equal(sd(l),p[2],tolerance=0.1)
    expect_equal(mean(g),p[1],tolerance=0.02); expect_equal(sd(g),p[2],tolerance=0.03)
  }
  zz = c(-3,-1,0,0.5,2)
  expect_false(is.unsorted(vary_beta(zz,0.7,0.1))); expect_false(is.unsorted(vary_lnorm(zz,2,1))); expect_false(is.unsorted(vary_gamma(zz,2,1)))
  expect_equal(vary_beta(0,0.5,0.1),0.5)                      # the median year
  expect_equal(vary_lnorm(0,2,1),2/sqrt(1+0.25))
  expect_equal(vary_beta(zz,0.7,0),rep(0.7,5)); expect_equal(vary_lnorm(zz,2,0),rep(2,5)); expect_equal(vary_gamma(zz,2,0),rep(2,5))
  # one mean and spread per value
  expect_equal(vary_beta(c(0,0),c(0.5,0.5),c(0.1,0)),c(0.5,0.5))
  expect_equal(vary_beta(zz,c(0.3,0.5,0.7,0.8,0.9),0.05)[2],vary_beta(-1,0.5,0.05))
  expect_true(all(is.finite(vary_beta(c(-9,9),0.96,0.02))))
})

test_that("the mapping functions check their inputs", {
  expect_error(vary_beta(0,0.96,0.2),"cannot have a standard deviation")
  expect_error(vary_beta(0,1.2,0.1),"between 0 and 1")
  expect_error(vary_beta(0,0.5,-0.1),"must not be negative")
  expect_error(vary_beta(c(0,1,2),c(0.5,0.6),0.1),"one value, or one per value")
  expect_error(vary_lnorm(0,0,1),"above 0"); expect_error(vary_gamma(0,-1,1),"above 0")
  expect_error(vary_beta(NA,0.5,0.1),"no missing"); expect_error(vary_from(0,numeric(0)),"no missing")
})

test_that("vary_from() draws the given values equally often, or between them", {
  v = c(0.61,0.83,0.70,0.79,0.74)
  set.seed(5); x = vary_from(rnorm(1e5),v)
  expect_true(all(x%in%v)); expect_equal(as.numeric(table(x))/1e5,rep(0.2,5),tolerance=0.03)
  expect_equal(vary_from(c(-3,3),v),c(0.61,0.83))
  s = vary_from(rnorm(1e4),v,smooth=TRUE)
  expect_true(all(s>=0.61 & s<=0.83)); expect_gt(length(unique(s)),1000)
  expect_equal(vary_from(0,v,smooth=TRUE),0.74)
})

test_that("year effects drive a vital-rates model and a projection", {
  set.seed(6)
  z = year_effects(30,pops=400,effects=c("surv","repro"),cor=0.6)
  model = vital_rates(fys=0.45,js=~vary_beta(surv,0.75,0.08),as=~vary_beta(surv,0.96,0.02),f=~vary_lnorm(repro,1.5,0.5),dur=9)
  x = model(z[[3]])
  expect_equal(nrow(x),400L); expect_gt(cor(x$js1,x$as),0.99); expect_gt(cor(x$js1,x$f),0.4)
  expect_silent(check_vital_rates(x))
  base = data.frame(fys=0.45,js1=0.75,as=0.96,f=1.5,dur1=9)
  N0 = cbind(juv1=rep(8,400),adult=rep(4,400))
  gone = function(year,N) mean(rowSums(N)==0)
  vary = project_from_rates(N0,function(year,N) rates_aas(model(z[[year]]),ref=base),years=30,keep=gone)
  const = project_from_rates(N0,rates_aas(base),years=30,keep=gone)
  expect_equal(dim(vary$totals),c(31L,2L))
  expect_gte(vary$kept[[31]],const$kept[[31]])               # variation does not lower the risk
  # the same years in every scenario
  set.seed(7); a = project_from_rates(N0,function(year,N) rates_aas(model(z[[year]]),ref=base),years=5)
  set.seed(7); b = project_from_rates(N0,function(year,N) rates_aas(model(z[[year]]),ref=base),years=5)
  expect_identical(a$N,b$N)
})

test_that("correlation among populations can differ by effect", {
  set.seed(11)
  z = year_effects(4000,pops=3,effects=c("year","fire"),pop_cor=c(0.3,1))
  y = sapply(z,function(d) d$year); f = sapply(z,function(d) d$fire)
  expect_equal(cor(y[1,],y[2,]),0.3,tolerance=0.1)
  expect_equal(f[1,],f[3,])
  expect_equal(c(sd(y),sd(f)),c(1,1),tolerance=0.03)
  # named, in another order
  set.seed(11)
  z2 = year_effects(4000,pops=3,effects=c("year","fire"),pop_cor=c(fire=1,year=0.3))
  expect_identical(unclass(z),unclass(z2))
  # one number is the same as that number for every effect
  set.seed(3); a = year_effects(5,pops=4,effects=c("a","b"),pop_cor=0.4)
  set.seed(3); b = year_effects(5,pops=4,effects=c("a","b"),pop_cor=c(0.4,0.4))
  expect_identical(unclass(a),unclass(b))
  expect_error(year_effects(5,pops=3,effects=c("a","b"),pop_cor=c(0.1,0.2,0.3)),"one per effect")
  expect_error(year_effects(5,pops=3,effects=c("a","b"),pop_cor=c(x=0.1,b=0.2)),"names of 'pop_cor'")
})

test_that("events happen as often as asked, in the worst years", {
  set.seed(12)
  z = rnorm(2e5)
  expect_equal(mean(vary_event(z,0.05)),0.05,tolerance=0.05)
  expect_true(max(z[vary_event(z,0.05)]) < min(z[!vary_event(z,0.05)]))
  expect_false(any(vary_event(z,0))); expect_true(all(vary_event(z,1)))
  expect_identical(vary_event(c(-3,3),c(0.5,0.5)),c(TRUE,FALSE))
  expect_error(vary_event(z,1.2),"between 0 and 1")
  expect_error(vary_event(1:3,c(0.1,0.2)),"one value")
  # a regional event strikes every population of a group together, groups apart
  zz = year_effects(1,pops=600,effects="fire",pop_cor=1,groups=rep(1:200,each=3))[[1]]
  hit = matrix(vary_event(zz$fire,0.3),ncol=3,byrow=TRUE)
  expect_true(all(rowSums(hit)%in%c(0,3)))
  expect_equal(mean(hit[,1]),0.3,tolerance=0.3)
  # in a model: adult survival halved in a fire year
  m = vital_rates(fys=0.4,js=0.7,as=~0.9*ifelse(vary_event(fire,0.3),0.5,1),f=1,dur=3)
  expect_equal(sort(unique(m(zz)$as)),c(0.45,0.9))
})

test_that("a range is covered evenly", {
  set.seed(13)
  v = vary_unif(rnorm(1e5),2,6)
  expect_equal(c(mean(v),sd(v)),c(4,4/sqrt(12)),tolerance=0.01)
  expect_true(all(v>=2 & v<=6))
  expect_equal(vary_unif(c(0,0),c(0,10),c(1,20)),c(0.5,15))
  expect_error(vary_unif(0,2,1),"not below")
})

test_that("fixed columns are added to every year", {
  u = data.frame(k=c(10,20,30))
  z = year_effects(3,pops=3,effects="year",fixed=u)
  expect_identical(names(z[[2]]),c("year","k"))
  expect_identical(z[[1]]$k,u$k); expect_identical(z[[3]]$k,u$k)
  expect_error(year_effects(3,pops=2,fixed=u),"one row per population")
  expect_error(year_effects(3,pops=3,effects="k",fixed=u),"named like an effect")
})

test_that("parameter sets: plain draws, with correlation", {
  set.seed(14)
  u = draw_effects(20000,c("a","b"),cor=0.5)
  expect_identical(names(u),c("set","a","b"))
  expect_identical(u$set,1:20000)
  expect_equal(c(mean(u$a),sd(u$a),sd(u$b)),c(0,1,1),tolerance=0.03)
  expect_equal(cor(u$a,u$b),0.5,tolerance=0.05)
  # each: rows of a set share its values
  v = draw_effects(5,c("a","b"),each=4)
  expect_identical(v$set,rep(1:5,each=4))
  expect_true(all(tapply(v$a,v$set,function(x) length(unique(x)))==1))
  expect_equal(nrow(v),20)
  expect_error(draw_effects(0),"'sets'")
  expect_error(draw_effects(3,each=0.5),"'each'")
  expect_error(draw_effects(3,c("a","set")),"'set'")
  expect_error(draw_effects(3,c("a","a")),"distinct")
})

test_that("a Latin hypercube uses every slice of every effect once", {
  set.seed(15)
  n = 50
  u = draw_effects(n,c("a","b","c"),lhs=TRUE)
  for(e in c("a","b","c")) expect_identical(sort(ceiling(pnorm(u[[e]])*n)),as.numeric(1:n))
  expect_false(identical(order(u$a),order(u$b)))
  # the stratification survives the mapping to a parameter
  s = vary_unif(u$a,0.9,0.98)
  expect_identical(sort(ceiling((s-0.9)/0.08*n)),as.numeric(1:n))
  b = vary_beta(u$b,0.8,0.05)
  expect_identical(sort(ceiling(pbeta(b,0.8*63,0.2*63)*n)),as.numeric(1:n))
  # effects are unrelated on average
  r = replicate(200,{w = draw_effects(40,c("a","b"),lhs=TRUE); cor(w$a,w$b)})
  expect_equal(mean(r),0,tolerance=0.05)
  expect_error(draw_effects(10,c("a","b"),cor=0.3,lhs=TRUE),"not available")
  # with runs of each set
  w = draw_effects(10,"a",each=3,lhs=TRUE)
  expect_identical(sort(ceiling(pnorm(w$a[seq(1,30,3)])*10)),as.numeric(1:10))
})

test_that("parameter sets taken as whole rows of draws", {
  set.seed(16)
  post = data.frame(js=seq(0.6,0.8,length.out=50)); post$as = post$js+0.15
  u = draw_effects(30,draws=post,each=2)
  expect_identical(names(u),c("set","js","as"))
  expect_equal(u$as-u$js,rep(0.15,60))
  expect_equal(anyDuplicated(u$js[seq(1,60,2)]),0)
  expect_message(v <- draw_effects(120,draws=post),"more than once")
  expect_true(all(v$js%in%post$js)); expect_equal(nrow(v),120)
  expect_message(draw_effects(5,draws=post,lhs=TRUE),"not used")
  expect_error(draw_effects(5,draws=data.frame(set=1:3)),"'set'")
  expect_error(draw_effects(5,draws=1:3),"data frame")
})

test_that("parameter sets and year effects drive a projection together", {
  set.seed(17)
  u = draw_effects(40,c("u_as","u_f"),each=25,lhs=TRUE)
  z = year_effects(15,pops=nrow(u),effects="year",fixed=u)
  m = vital_rates(fys=0.45,js=0.75,as=~vary_beta(year,vary_unif(u_as,0.80,0.98),0.01),f=~vary_unif(u_f,0.5,2.5),dur=4)
  r1 = m(z[[1]])
  expect_equal(nrow(r1),1000)
  expect_true(all(tapply(r1$f,u$set,function(x) length(unique(x)))==1))
  expect_true(all(tapply(r1$as,u$set,function(x) length(unique(x)))>1))
  N0 = cbind(juv1=rep(6,1000),adult=rep(4,1000))
  out = project_from_rates(N0,function(year,N) rates_aas(m(z[[year]])),years=15)
  size = tapply(rowSums(out$N),u$set,mean)
  i = seq(1,1000,25)
  a = vary_unif(u$u_as[i],0.80,0.98); f = vary_unif(u$u_f[i],0.5,2.5)
  # both parameters show in the results by set
  co = summary(lm(log(size+1)~a+f))$coefficients
  expect_true(all(co[c("a","f"),"t value"]>5))
})
