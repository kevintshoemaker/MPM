# Stochastic projection ---------------------------------

# is the mean of x within z standard errors of mu?
near <- function(x,mu,z=5) abs(mean(x)-mu) <= z*stats::sd(x)/sqrt(length(x)) + 1e-12

aas1 <- function() rates_aas(data.frame(fys=0.45,js1=0.75,as=0.96,f=1.5,dur1=9))

test_that("nobody is lost or made when nothing dies or is born", {
  to = rbind(c(1,2,3),c(2,3,NA),c(3,1,NA))
  prob = rbind(c(0.5,0.4,0.1),c(0.6,0.4,0),c(0.7,0.3,0))
  rt = rate_table(surv=rep(1,3),to=to,prob=prob)
  set.seed(1); N = matrix(rpois(3000,20),1000,3)
  y = project_step(N,rt)
  expect_equal(rowSums(y$N),rowSums(N))
  expect_true(all(y$N==floor(y$N)) && all(y$N>=0))
  expect_equal(sum(y$deaths),0); expect_equal(sum(y$births),0)
  # with deaths: survivors plus deaths are the animals there were
  rt2 = rate_table(surv=c(0.3,0.6,0.8),to=to,prob=prob)
  y2 = project_step(N,rt2)
  expect_equal(rowSums(y2$N)+rowSums(y2$deaths),rowSums(N))
})

test_that("means equal the matrix times the numbers, and variances the binomial and Poisson ones", {
  rt = aas1(); M = rate_matrix(rt)
  set.seed(2); P = 2e5
  y = project_step(cbind(rep(20,P),rep(10,P)),rt)
  mu = drop(M%*%c(20,10))
  expect_true(near(y$N[,1],mu[1])); expect_true(near(y$N[,2],mu[2]))
  expect_equal(colnames(y$N),c("juv1","adult"))
  # adults that survive: binomial; recruits: Poisson
  expect_equal(var(10-y$deaths[,2]),10*0.96*0.04,tolerance=0.03)
  expect_equal(var(y$recruits[,1]),10*1.5*0.45,tolerance=0.03)
  expect_true(near(y$recruits[,1],10*1.5*0.45))
  expect_true(near(y$births,15)); expect_true(all(y$breeders[,2]==10))
  # three destinations and a share that breeds
  to = rbind(c(1,2,3),c(2,3,NA),c(3,NA,NA))
  prob = rbind(c(0.5,0.4,0.1),c(0.6,0.4,0),c(1,0,0))
  size = rate_table(surv=c(0.3,0.6,0.8),to=to,prob=prob,frac_repro=c(0,0.5,1),fec=c(0,2,6),fys=0.2,
                    classes=c("small","medium","large"))
  N = cbind(rep(40,P),rep(15,P),rep(6,P))
  z = project_step(N,size); mu = drop(rate_matrix(size)%*%c(40,15,6))
  for(j in 1:3) expect_true(near(z$N[,j],mu[j]))
  expect_true(near(z$breeders[,2],7.5)); expect_true(near(z$births,7.5*2+6*6))
  # breeders binomial, births Poisson given breeders, recruits binomial given births
  expect_equal(var(z$births),7.5*2+36 + 2^2*15*0.25,tolerance=0.03)
})

test_that("two newborn classes share the births", {
  two = rate_table(surv=c(0.5,0.6,0.9,0.85),to=c(3,4,3,4),frac_repro=c(0,0,1,0),fec=3,fys=cbind(0.3,0.2),
                   born_into=1:2,born_share=c(0.6,0.4),classes=c("jf","jm","af","am"))
  set.seed(3); P = 1e5
  y = project_step(matrix(c(5,5,8,8),P,4,byrow=TRUE),two)
  expect_true(near(y$recruits[,1],8*3*0.6*0.3)); expect_true(near(y$recruits[,2],8*3*0.4*0.2))
  expect_equal(colnames(y$recruits),c("jf","jm"))
  mu = drop(rate_matrix(two)%*%c(5,5,8,8))
  for(j in 1:4) expect_true(near(y$N[,j],mu[j]))
})

test_that("the same distribution as the tortoise model's yearly draw", {
  set.seed(4); P = 2e5
  x = data.frame(fys=0.3,js1=0.85,as=0.96,f=1.2,dur1=12)
  rt = rates_aas(x)
  r = data.frame(stay=rt$surv[1,1]*rt$prob[1,1,1],mature=rt$surv[1,1]*rt$prob[1,1,2],fec=1.2*0.3,adsurv=0.96)
  juv = rep(30,P); ad = rep(10,P)
  for(ceil in c(Inf,11)){
    a = do.stoch.proj(juv,ad,r,ceil=ceil)
    b = project_step(cbind(juv,ad),rt,cap=if(is.finite(ceil)) list(class="adult",n=ceil))$N
    for(j in 1:2){
      se = sqrt(var(a[,j])/P+var(b[,j])/P)
      expect_lt(abs(mean(a[,j])-mean(b[,j])),5*se)
      expect_equal(var(b[,j]),var(a[,j]),tolerance=0.03)
    }
    expect_lt(max(abs(table(factor(a[,2],0:14))-table(factor(b[,2],0:14)))/P),0.006)
  }
})

test_that("ceiling: arrivals wait in their own class, nobody dies of it", {
  rt = aas1(); set.seed(5); P = 5e4
  N = cbind(rep(40,P),rep(10,P))
  y = project_step(N,rt,cap=list(class="adult",n=11))
  expect_true(all(y$N[,2]<=11))
  expect_gt(mean(y$blocked),0)
  expect_equal(rowSums(y$N)-rowSums(y$recruits)+rowSums(y$deaths),rowSums(N))
  # the ceiling does not change survival or births
  expect_true(near(rowSums(y$deaths),40*(1-0.75)+10*0.04)); expect_true(near(y$births,15))
  # adults already above the ceiling stay; no room for arrivals
  over = project_step(cbind(rep(40,P),rep(30,P)),rt,cap=list(class=2,n=11))
  expect_true(near(over$N[,2],30*0.96)); expect_equal(sum(over$blocked>0)>0,TRUE)
  # NA: no capacity; Inf: no limit; one ceiling per population
  none = project_step(N,rt,cap=list(class="adult",n=NA))
  expect_true(all(none$N[,2]<=10))
  expect_equal(sum(project_step(N,rt,cap=list(class="adult",n=Inf))$blocked),0)
  mix = project_step(N,rt,cap=list(class="adult",n=rep(c(10,Inf),each=P/2)))
  expect_equal(sum(mix$blocked[-(1:(P/2))]),0); expect_gt(sum(mix$blocked[1:(P/2)]),0)
  # several classes feeding the capped class share the room
  to = rbind(c(1,3),c(2,3),c(3,NA)); prob = rbind(c(0.5,0.5),c(0.5,0.5),c(1,0))
  three = rate_table(surv=rep(1,3),to=to,prob=prob)
  s = project_step(matrix(c(20,20,5),P,3,byrow=TRUE),three,cap=list(class=3,n=9))
  expect_true(all(s$N[,3]==9)); expect_equal(rowSums(s$N),rep(45,P))
  expect_true(near(s$N[,1]-s$N[,2],0))
  # an age class cannot be held back
  ur = rates_unroll(data.frame(fys=0.45,js1=0.75,as=0.96,f=1.5,dur1=3))
  expect_error(project_step(rep(5,4),ur,cap=list(class="age4",n=3)),"cannot stay in their class")
  expect_error(project_step(N,rt,cap=list(class="nope",n=3)),"no such class")
  expect_error(project_step(N,rt,cap=list(n=3)),"must be a list")
})

test_that("survival that depends on breeding", {
  rt = rate_table(surv=c(0.5,0.9),to=c(2,2),frac_repro=c(0,0.4),fec=2,fys=0.5,surv_repro=c(0.5,0.3))
  M = rate_matrix(rt)
  expect_equal(M[2,2],0.4*0.3+0.6*0.9)
  expect_equal(lambda_from_rates(rt),max(Re(eigen(M)$values)),tolerance=1e-12)
  expect_equal(rate_matrix(rt[1]),M)
  set.seed(6); P = 1e5
  y = project_step(cbind(rep(10,P),rep(30,P)),rt)
  mu = drop(M%*%c(10,30))
  expect_true(near(y$N[,1],mu[1])); expect_true(near(y$N[,2],mu[2]))
  # breeders that all die
  dead = rate_table(surv=c(0.5,1),to=c(2,2),frac_repro=c(0,0.4),fec=2,fys=0.5,surv_repro=c(0.5,0))
  d = project_step(cbind(rep(0,P),rep(30,P)),dead)
  expect_equal(d$deaths[,2],d$breeders[,2])
  expect_error(rate_table(surv=c(0.5,0.9),to=c(2,2),surv_repro=c(0.5,1.3)),"surv_repro")
  # leaving it out changes nothing
  a = rate_table(surv=c(0.5,0.9),to=c(2,2),frac_repro=c(0,1),fec=2,fys=0.5)
  expect_null(a$surv_repro)
})

test_that("which rates apply to which population", {
  x = data.frame(fys=0.45,js1=c(0.5,0.9),as=0.96,f=1.5,dur1=9)
  rt = rates_aas(x); set.seed(7); P = 4e4
  N = cbind(rep(50,P),rep(0,P))
  ix = rep(1:2,each=P/2)
  y = project_step(N,rt,index=ix)
  expect_true(near(rowSums(y$N[1:(P/2),]),25)); expect_true(near(rowSums(y$N[-(1:(P/2)),]),45))
  expect_error(project_step(N,rt),"give 'index'")
  expect_error(project_step(N,rt,index=rep(3,P)),"per population")
  # no rate set for an empty population is fine; for an occupied one it is not
  N2 = N; N2[1:10,] = 0; ix2 = ix; ix2[1:10] = NA
  expect_equal(sum(project_step(N2,rt,index=ix2)$N[1:10,]),0)
  ix2[11] = NA
  expect_error(project_step(N2,rt,index=ix2),"population 11")
  # one population as a vector
  v = project_step(c(juv1=20,adult=10),aas1())
  expect_equal(names(v$N),c("juv1","adult"))
  expect_error(project_step(c(20.5,10),aas1()),"whole numbers")
  expect_error(project_step(c(20,10,1),aas1()),"one column per class")
  expect_error(project_step(c(20,10),matrix(0,2,2)),"rate table")
})

test_that("animals in a class with no survival and no breeding are reported", {
  ur = rates_unroll(data.frame(fys=0.45,js1=0.75,as=0.96,f=1.5,dur1=c(3,3),old_age=c(6,8),max_age=c(6,8)))
  N = matrix(0,2,8); N[,7] = 4
  expect_warning(project_step(N,ur),"4 animal")
  N[1,7] = 0
  expect_silent(project_step(N,ur))
})

test_that("many years: constant rates, a list, a function, a step after, what is kept", {
  rt = aas1(); set.seed(8); P = 3000
  N0 = cbind(juv1=rep(20,P),adult=rep(10,P))
  out = project_from_rates(N0,rt,years=15)
  expect_s3_class(out,"mpm_projection"); expect_output(print(out),"3000 population")
  expect_equal(dim(out$totals),c(16,2)); expect_equal(unname(out$totals[1,]),c(20,10)*P)
  expect_equal(unname(out$totals[16,]),unname(colSums(out$N)))
  expect_equal(colnames(out$events),c("breeders","births","recruits","deaths","blocked"))
  # totals follow the matrix
  ex = c(20,10)*P; for(t in 1:15) ex = drop(rate_matrix(rt)%*%ex)
  expect_equal(unname(out$totals[16,]),unname(ex),tolerance=0.03)
  # births, deaths and totals add up each year
  expect_equal(unname(diff(rowSums(out$totals))),unname(out$events[,"recruits"]-out$events[,"deaths"]))
  # a list of tables and a function give the same as the fixed table, draw for draw
  set.seed(9); a = project_from_rates(N0,rt,years=4)
  set.seed(9); b = project_from_rates(N0,rep(list(rt),4),years=4)
  set.seed(9); d = project_from_rates(N0,function(year,N) rt,years=4)
  set.seed(9); e = project_from_rates(N0,function(year,N) list(rates=rt),years=4)
  expect_identical(a$N,b$N); expect_identical(a$N,d$N); expect_identical(a$N,e$N)
  # everything kept, or a summary
  set.seed(9); f = project_from_rates(N0,rt,years=4,keep="all")
  expect_equal(dim(f$kept),c(P,2,5)); expect_identical(f$kept[,,5],f$N); expect_identical(f$kept[,,1],N0*1)
  g = project_from_rates(N0,rt,years=4,keep=function(year,N) c(year,sum(N)))
  expect_length(g$kept,5); expect_equal(g$kept[[1]],c(0,30*P))
  # a step after each year: remove all juveniles
  h = project_from_rates(N0,rt,years=3,after=function(year,N){ N[,1] = 0; N })
  expect_equal(unname(h$totals[-1,1]),c(0,0,0))
  expect_error(project_from_rates(N0,rt,years=2,after=function(year,N) N/3),"whole numbers")
  expect_error(project_from_rates(N0,list(rt),years=2),"one rate table per year")
  expect_error(project_from_rates(N0,function(year,N) 1,years=2),"must return a rate table")
  expect_error(project_from_rates(N0,rt,years=0),"at least 1")
  expect_error(project_from_rates(N0,rt,years=2,keep="some"),"keep")
})

test_that("density and a ceiling through the rates function", {
  model = vital_rates(fys=0.45,js=0.75,as=0.96,f=~1.5*pmax(0,1-adults/30),dur=9)
  dd = function(year,N) rates_aas(model(data.frame(adults=N[,"adult"])))
  set.seed(10); P = 2000
  N0 = cbind(juv1=rep(20,P),adult=rep(10,P))
  out = project_from_rates(N0,dd,years=60)
  expect_lt(mean(out$N[,"adult"]),30); expect_gt(mean(out$N[,"adult"]),5)
  # rate sets for occupied populations only, and a ceiling that changes by year
  rt = aas1()
  occ = function(year,N){
    k = which(rowSums(N)>0); ix = rep(NA_integer_,nrow(N)); ix[k] = 1L
    list(rates=rt,index=ix,cap=list(class="adult",n=10+year))
  }
  N1 = N0; N1[1:50,] = 0
  o = project_from_rates(N1,occ,years=5,keep="all")
  expect_equal(sum(o$N[1:50,]),0)
  for(t in 1:5) expect_true(all(o$kept[,2,t+1]<=10+t))
})

test_that("rates_unroll(by_breeding = TRUE) is the same model with survival split by breeding", {
  set.seed(11); n = 40
  d = data.frame(fys=runif(n,.1,.6),js1=runif(n,.4,.9),js2=runif(n,.5,.95),as=runif(n,.8,.98),f=runif(n,.2,4),
                 dur1=sample(2:5,n,TRUE),dur2=sample(3:8,n,TRUE),js1_min=runif(n,.2,.4),js2_min=NA_real_)
  d = transform(d,dur1_min=dur1-1,dur1_max=dur1+2,dur2_min=dur2-2,dur2_max=dur2+3)
  for(x in list(d,transform(d,old_age=sample(20:30,n,TRUE),max_age=sample(35:50,n,TRUE)),d[c("fys","js1","as","f","dur1")])){
    a = suppressWarnings(rates_unroll(x)); b = suppressWarnings(rates_unroll(x,by_breeding=TRUE))
    expect_null(a$surv_repro); expect_equal(dim(b$surv_repro),dim(b$surv))
    expect_lt(max(sapply(1:n,function(i) max(abs(rate_matrix(a,i)-rate_matrix(b,i))))),1e-12)
    expect_equal(lambda_from_rates(b),lambda_from_rates(a),tolerance=1e-12)
    expect_equal(r0_from_rates(b),r0_from_rates(a),tolerance=1e-12)
    expect_identical(b$frac_repro,a$frac_repro)
  }
  # fixed duration: juveniles at juvenile survival, breeders at adult survival,
  # and anyone of breeding age who does not breed at juvenile survival
  s = rates_unroll(data.frame(fys=0.3,js1=0.85,as=0.96,f=1,dur1=4),by_breeding=TRUE)
  expect_equal(unname(s$surv[1,]),rep(0.85,5)); expect_equal(unname(s$surv_repro[1,]),rep(0.96,5))
  # with a maximum age both are 0 from that age, and non-breeders decline in step with adults
  z = rates_unroll(data.frame(fys=0.3,js1=0.8,as=0.9,f=1,dur1=3,old_age=6,max_age=10),by_breeding=TRUE)
  expect_equal(unname(z$surv_repro[1,6:10]),0.9*c(1,.75,.5,.25,0)); expect_equal(unname(z$surv[1,6:10]),0.8*c(1,.75,.5,.25,0))
})

test_that("a ceiling on breeders, with either survival for those held back", {
  x = data.frame(fys=0.5,js1=0.85,as=0.96,f=1,dur1=4)
  one = rates_unroll(x); two = rates_unroll(x,by_breeding=TRUE)
  set.seed(12); P = 1e5
  N = matrix(c(10,10,10,10,60),P,5,byrow=TRUE)
  free = project_step(N,one)
  a = project_step(N,one,cap=list(breeders=TRUE,n=40))
  b = project_step(N,two,cap=list(breeders=TRUE,n=40))
  expect_true(all(free$breeders[,5]==60)); expect_equal(sum(free$blocked),0)
  for(y in list(a,b)){
    expect_true(all(rowSums(y$breeders)==40)); expect_true(all(y$blocked==20))
    expect_true(near(y$births,40)); expect_true(near(y$recruits[,1],20))
    expect_equal(rowSums(y$N)-rowSums(y$recruits)+rowSums(y$deaths),rowSums(N))
  }
  # held back: survival of their age class, or juvenile survival
  expect_true(near(a$deaths[,5],60*0.04)); expect_true(near(free$deaths[,5],60*0.04))
  expect_true(near(b$deaths[,5],40*0.04+20*0.15))
  # below the ceiling nothing changes; one ceiling per population; NA is no capacity
  expect_equal(sum(project_step(N,one,cap=list(breeders=TRUE,n=60))$blocked),0)
  mix = project_step(N,one,cap=list(breeders=TRUE,n=rep(c(40,Inf,NA),length.out=P)))
  expect_equal(unique(mix$blocked[seq(1,P,3)]),20); expect_equal(unique(mix$blocked[seq(2,P,3)]),0)
  expect_equal(sum(mix$births[seq(3,P,3)]),0)
  # breeders of several classes share the places in proportion to their numbers
  to = rbind(c(1,2),c(2,NA)); st = rate_table(surv=c(0.9,0.9),to=to,prob=rbind(c(0.5,0.5),c(1,0)),frac_repro=c(0.5,1),fec=1,fys=0.5)
  s = project_step(matrix(c(40,30),P,2,byrow=TRUE),st,cap=list(breeders=TRUE,n=20))
  expect_true(all(rowSums(s$breeders)<=20)); expect_true(near(s$breeders[,1],sum(dbinom(0:40,40,0.5)*20*(0:40)/(0:40+30))))
  expect_error(project_step(N,one,cap=list(breeders=TRUE,class="age5",n=3)),"one of")
  expect_error(project_step(N,one,cap=3),"must be a list")
})

test_that("long run under a ceiling on breeders: the waiting pool depends on how those held back survive", {
  # expected numbers: 286 not yet of breeding age, 100 breeders, and 78 or 21 waiting
  x = data.frame(fys=1,js1=0.85,as=0.96,f=0.5,dur1=12)
  set.seed(13); P = 400; N0 = matrix(c(rep(17,12),50),P,13,byrow=TRUE)
  cap = list(breeders=TRUE,n=100)
  one = project_from_rates(N0,rates_unroll(x),years=300,cap=cap)
  two = project_from_rates(N0,rates_unroll(x,by_breeding=TRUE),years=300,cap=cap)
  expect_equal(mean(one$N[,13]),178,tolerance=0.05); expect_equal(mean(two$N[,13]),121,tolerance=0.05)
  expect_equal(mean(rowSums(one$N[,1:12])),286,tolerance=0.05); expect_equal(mean(rowSums(two$N[,1:12])),286,tolerance=0.05)
  expect_equal(one$events[300,"breeders"]/P,100,tolerance=0.01)
})

test_that("breeding status as classes: skipped breeding, and breeders that keep their place under a ceiling", {
  # classes: juvenile, non-breeder, breeder; a breeder skips the next year with probability 0.6
  to = rbind(c(1,3),c(2,3),c(2,3))
  x = rate_table(surv=c(0.8,0.9,0.85),to=to,prob=rbind(c(0.7,0.3),c(0.5,0.5),c(0.6,0.4)),frac_repro=c(0,0,1),fec=2,fys=0.4)
  M = rate_matrix(x,1)
  expect_equal(lambda_from_rates(x),Re(eigen(M)$values[1]),tolerance=1e-12)
  set.seed(14); P = 1e5; N = matrix(c(40,20,30),P,3,byrow=TRUE)
  y = project_step(N,x)
  for(c in 1:3) expect_true(near(y$N[,c],(M%*%c(40,20,30))[c]))
  expect_true(all(y$breeders[,3]==30)); expect_equal(sum(y$breeders[,1:2]),0)
  # breeders that never skip: survivors keep their place and newcomers fill the room that is left
  z = rate_table(surv=c(0.8,0.9,0.85),to=to,prob=rbind(c(0.7,0.3),c(0.5,0.5),c(0,1)),frac_repro=c(0,0,1),fec=2,fys=0.4)
  w = project_step(N,z,cap=list(class=3,n=30))
  expect_true(all(w$N[,3]<=30)); expect_true(all(w$N[w$blocked>0,3]==30)); expect_gt(mean(w$N[,3]==30),0.999)
  expect_true(near(w$blocked,40*0.8*0.3+20*0.9*0.5-30*0.15))
  expect_true(near(w$N[,2],20*0.9-(20*0.9*0.5/(40*0.8*0.3+20*0.9*0.5))*30*0.15,z=6))
  expect_equal(rowSums(w$N)-rowSums(w$recruits)+rowSums(w$deaths),rowSums(N))
})

test_that("breeders that leave no young of their own (males) still pay the survival cost of breeding", {
  # classes: female, male; both breed with probability 0.6, only females have fecundity
  x = rate_table(surv=c(0.9,0.9),to=rbind(1,2),prob=rbind(1,1),frac_repro=c(0.6,0.6),fec=c(2,0),fys=0.3,
                 born_into=1:2,born_share=c(0.5,0.5),surv_repro=c(0.5,0.4))
  set.seed(15); P = 1e5; N = matrix(c(50,50),P,2,byrow=TRUE)
  y = project_step(N,x); M = rate_matrix(x,1)
  expect_true(near(y$breeders[,2],30)); expect_true(near(y$deaths[,2],30*0.6+20*0.1))
  for(c in 1:2) expect_true(near(y$N[,c],(M%*%c(50,50))[c]))
  # a ceiling on breeders limits the classes with fecundity only
  z = project_step(N,x,cap=list(breeders=TRUE,n=10))
  expect_true(all(z$breeders[,1]<=10)); expect_true(near(z$breeders[,2],30))
})

test_that("survivors are returned by class of origin and destination", {
  to = rbind(c(1,2,3),c(2,3,NA),c(3,NA,NA))
  rt = rate_table(surv=c(0.4,0.6,0.8),to=to,prob=rbind(c(0.5,0.3,0.2),c(0.6,0.4,0),c(1,0,0)),frac_repro=c(0,0.5,1),fec=c(0,5,9),fys=0.1)
  set.seed(31); P = 2e4; N = matrix(c(200,100,50),P,3,byrow=TRUE)
  y = project_step(N,rt)
  expect_equal(dim(y$survivors),c(P,3L,3L))
  expect_equal(unname(apply(y$survivors,1:2,sum)),unname(N-y$deaths))
  arr = N*0
  for(c in 1:3) for(d in which(!is.na(to[c,]))) arr[,to[c,d]] = arr[,to[c,d]] + y$survivors[,c,d]
  arr[,1] = arr[,1] + y$recruits[,1]
  expect_equal(unname(y$N),arr)
  expect_true(abs(mean(y$survivors[,1,3])-200*0.4*0.2) < 5*sd(y$survivors[,1,3])/sqrt(P))
  expect_equal(sum(y$survivors[,2,3]),0); expect_equal(sum(y$survivors[,3,2:3]),0)
  v = project_step(c(200,100,50),rt)
  expect_equal(dim(v$survivors),c(1L,3L,3L))
})

test_that("a ceiling on the total removes animals at random", {
  rt = rates_aas(data.frame(fys=0.45,js1=0.75,as=0.96,f=1.5,dur1=9))
  N = cbind(juv1=rep(60,4000),adult=rep(40,4000))
  set.seed(31); y = project_step(N,rt,cap=list(total=TRUE,n=50))
  set.seed(31); y0 = project_step(N,rt)
  expect_true(all(rowSums(y$N)==pmin(50,rowSums(y0$N))))
  expect_identical(y$N+y$removed,y0$N)
  expect_identical(y$deaths,y0$deaths); expect_identical(y$recruits,y0$recruits)
  expect_null(y0$removed)
  # every animal equally likely: each class loses in proportion
  expect_equal(unname(colSums(y$removed)/colSums(y0$N)),rep(sum(y$removed)/sum(y0$N),2),tolerance=0.01)
  # a ceiling that does not bind, and one per population
  expect_identical(project_step(N[1:3,],rt,cap=list(total=TRUE,n=Inf))$removed,matrix(0,3,2,dimnames=list(NULL,c("juv1","adult"))))
  set.seed(32); v = project_step(N[1:4,],rt,cap=list(total=TRUE,n=c(10,20,0,NA)))
  expect_identical(rowSums(v$N),c(10,20,0,0))
  # some classes only
  set.seed(33); a = project_step(N,rt,cap=list(total=TRUE,n=30,classes="adult"))
  expect_true(max(a$N[,"adult"])<=30); expect_true(all(a$removed[,"juv1"]==0))
  # one population as a vector
  set.seed(34); one = project_step(c(60,40),rt,cap=list(total=TRUE,n=25))
  expect_equal(sum(one$N),25)
  # unrolled models
  ru = rates_unroll(data.frame(fys=0.45,js1=0.75,as=0.96,f=1.5,dur1=4))
  Nu = matrix(20,200,5)
  set.seed(35); yu = project_step(Nu,ru,cap=list(total=TRUE,n=40))
  expect_true(all(rowSums(yu$N)==40))
  expect_error(project_step(N,rt,cap=list(total=TRUE,breeders=TRUE,n=5)),"one of")
  expect_error(project_step(N,rt,cap=list(total=TRUE,class="adult",n=5)),"one of")
  expect_error(project_step(N,rt,cap=list(breeders=TRUE,classes="adult",n=5)),"goes with")
  expect_error(project_step(N,rt,cap=list(total=TRUE,n=5,classes="old")),"must name classes")
})

test_that("a growing population levels off under a ceiling on the total", {
  rt = rates_aas(data.frame(fys=0.45,js1=0.75,as=0.96,f=3,dur1=3))
  expect_gt(lambda_from_rates(rt),1.1)
  N0 = cbind(juv1=rep(10,200),adult=rep(10,200))
  set.seed(36)
  out = project_from_rates(N0,rt,years=40,cap=list(total=TRUE,n=100),keep=function(year,N) range(rowSums(N)))
  expect_true(all(vapply(out$kept,max,0)<=100))
  expect_equal(out$kept[[41]],c(100,100))
  expect_identical(colnames(out$events),c("breeders","births","recruits","deaths","blocked","removed"))
  expect_gt(out$events[40,"removed"],0)
  expect_equal(out$events[1,"removed"],0)
  # with first-year steps the columns keep their places
  rs = rate_table(surv=0.8,to=matrix(1,1,1),prob=matrix(1,1,1),fec=2,fys_steps=c(hatch=0.6,fry=0.5))
  set.seed(37); o2 = project_from_rates(matrix(20,50,1),rs,years=10,cap=list(total=TRUE,n=30))
  expect_identical(colnames(o2$events),c("breeders","births","recruits","deaths","blocked","hatch","fry","removed"))
  expect_true(all(o2$events[,"fry"]==o2$events[,"recruits"]))
  expect_true(all(o2$N<=30))
})

test_that("sizes are kept and summarised: extinction, thresholds and time", {
  rt = rates_aas(data.frame(fys=0.45,js1=0.75,as=0.96,f=1.5,dur1=9))
  N0 = cbind(juv1=rep(8,300),adult=rep(4,300))
  set.seed(41); a = project_from_rates(N0,rt,years=30,keep="all")
  set.seed(41); z = project_from_rates(N0,rt,years=30,keep="sizes")
  expect_identical(dim(z$kept),c(300L,31L))
  expect_identical(unname(z$kept),unname(apply(a$kept,c(1,3),sum)))
  expect_identical(z$N,a$N)
  s = summary(z); sa = summary(a)
  expect_identical(s$by_year,sa$by_year)
  S = z$kept
  expect_identical(names(s$by_year),c("year","runs","below","ever","mean","lower","median","upper"))
  expect_equal(s$by_year$year,0:30); expect_true(all(s$by_year$runs==300))
  expect_equal(s$by_year$below,unname(colMeans(S==0)))
  expect_equal(s$by_year$ever,s$by_year$below)      # nobody arrives, so extinction is final
  expect_equal(s$by_year$mean,unname(colMeans(S)))
  expect_equal(s$by_year$median,unname(apply(S,2,median)))
  expect_equal(s$by_year$upper,unname(apply(S,2,quantile,0.95)))
  expect_identical(s$final,s$by_year[31,],ignore_attr=TRUE)
  # time: first year with nobody left
  first = apply(S==0,1,function(v) if(any(v)) which(v)[1]-1 else NA)
  expect_equal(unname(s$time),unname(first))
  expect_equal(mean(!is.na(s$time)),s$final$ever)
  # a threshold: runs can recover, so 'ever' is at least 'below' and never falls
  q = summary(z,threshold=8)
  expect_equal(q$by_year$below,unname(colMeans(S<=8)))
  expect_true(all(q$by_year$ever>=q$by_year$below)); expect_true(all(diff(q$by_year$ever)>=0))
  expect_true(any(q$by_year$ever>q$by_year$below))
  expect_equal(q$final$ever,mean(apply(S<=8,1,any)))
  expect_equal(summary(z,threshold=12)$time,rep(0,300),ignore_attr=TRUE)
  # classes, with the full record
  ad = summary(a,threshold=2,classes="adult")
  expect_equal(ad$by_year$below,unname(colMeans(a$kept[,"adult",]<=2)))
  expect_error(summary(z,classes="adult"),"keep = \"all\"")
  expect_error(summary(a,classes="old"),"must name classes")
  expect_error(summary(project_from_rates(N0,rt,years=2)),"keep = \"sizes\"")
  expect_error(summary(z,threshold=-1),"threshold"); expect_error(summary(z,probs=c(0.9,0.1)),"probs")
  expect_output(print(s),"extinct in year 30"); expect_output(print(q),"at or below 8")
})

test_that("summaries by parameter set and for runs of several populations", {
  set.seed(42)
  u = draw_effects(6,"u_as",each=50,lhs=TRUE)
  m = vital_rates(fys=0.45,js=0.75,as=~vary_unif(u_as,0.6,0.98),f=1.5,dur=4)
  N0 = cbind(juv1=rep(6,300),adult=rep(4,300))
  out = project_from_rates(N0,rates_aas(m(u)),years=25,keep="sizes")
  s = summary(out,by=u$set)
  expect_identical(names(s$by_year)[1:3],c("by","year","runs"))
  expect_equal(nrow(s$by_year),6*26); expect_equal(nrow(s$final),6)
  expect_identical(s$final$by,1:6); expect_true(all(s$final$runs==50))
  expect_equal(s$final$ever,as.numeric(tapply(rowSums(out$N)==0,u$set,mean)))
  expect_lt(cor(s$final$ever,vary_unif(u$u_as[!duplicated(u$set)],0.6,0.98)),-0.5)
  expect_output(print(s),"6 sets of runs")
  # three populations to a run: the run is extinct when all three are
  g = rep(1:100,each=3)
  sg = summary(out,groups=g)
  tot = rowsum(out$kept,g)
  expect_equal(length(sg$time),100)
  expect_equal(sg$by_year$below,unname(colMeans(tot==0)))
  expect_equal(sg$by_year$mean,unname(colMeans(tot)))
  # labels per row or per run
  lab = rep(c("a","b"),each=150)
  s1 = summary(out,groups=g,by=lab); s2 = summary(out,groups=g,by=rep(c("a","b"),each=50))
  expect_identical(s1$by_year,s2$by_year); expect_identical(s1$final$runs,c(50L,50L))
  expect_error(summary(out,groups=g,by=rep(1:2,150)),"same for all rows of a run")
  expect_error(summary(out,by=1:7),"'by' needs"); expect_error(summary(out,groups=1:7),"'groups' needs")
})
