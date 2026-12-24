# Stochastic projection ---------------------------------

# is the mean of x within z standard errors of mu?
near <- function(x,mu,z=5) abs(mean(x)-mu) <= z*stats::sd(x)/sqrt(length(x)) + 1e-12

aas1 <- function() rates_aas(data.frame(fys=0.45,js1=0.75,as=0.96,f=1.5,dur1=9))

test_that("nobody is lost or made when nothing dies or is born", {
  to = rbind(c(1,2,3),c(2,3,NA),c(3,1,NA))
  prob = rbind(c(0.5,0.4,0.1),c(0.6,0.4,0),c(0.7,0.3,0))
  rt = rate_table(surv=rep(1,3),to=to,prob=prob)
  set.seed(1); N = matrix(rpois(3000,20),1000,3)
  y = project_year(N,rt)
  expect_equal(rowSums(y$N),rowSums(N))
  expect_true(all(y$N==floor(y$N)) && all(y$N>=0))
  expect_equal(sum(y$deaths),0); expect_equal(sum(y$births),0)
  # with deaths: survivors plus deaths are the animals there were
  rt2 = rate_table(surv=c(0.3,0.6,0.8),to=to,prob=prob)
  y2 = project_year(N,rt2)
  expect_equal(rowSums(y2$N)+rowSums(y2$deaths),rowSums(N))
})

test_that("means equal the matrix times the numbers, and variances the binomial and Poisson ones", {
  rt = aas1(); M = rate_matrix(rt)
  set.seed(2); P = 2e5
  y = project_year(cbind(rep(20,P),rep(10,P)),rt)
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
  z = project_year(N,size); mu = drop(rate_matrix(size)%*%c(40,15,6))
  for(j in 1:3) expect_true(near(z$N[,j],mu[j]))
  expect_true(near(z$breeders[,2],7.5)); expect_true(near(z$births,7.5*2+6*6))
  # breeders binomial, births Poisson given breeders, recruits binomial given births
  expect_equal(var(z$births),7.5*2+36 + 2^2*15*0.25,tolerance=0.03)
})

test_that("two newborn classes share the births", {
  two = rate_table(surv=c(0.5,0.6,0.9,0.85),to=c(3,4,3,4),frac_repro=c(0,0,1,0),fec=3,fys=cbind(0.3,0.2),
                   born_into=1:2,born_share=c(0.6,0.4),classes=c("jf","jm","af","am"))
  set.seed(3); P = 1e5
  y = project_year(matrix(c(5,5,8,8),P,4,byrow=TRUE),two)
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
    b = project_year(cbind(juv,ad),rt,cap=if(is.finite(ceil)) list(class="adult",n=ceil))$N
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
  y = project_year(N,rt,cap=list(class="adult",n=11))
  expect_true(all(y$N[,2]<=11))
  expect_gt(mean(y$blocked),0)
  expect_equal(rowSums(y$N)-rowSums(y$recruits)+rowSums(y$deaths),rowSums(N))
  # the ceiling does not change survival or births
  expect_true(near(rowSums(y$deaths),40*(1-0.75)+10*0.04)); expect_true(near(y$births,15))
  # adults already above the ceiling stay; no room for arrivals
  over = project_year(cbind(rep(40,P),rep(30,P)),rt,cap=list(class=2,n=11))
  expect_true(near(over$N[,2],30*0.96)); expect_equal(sum(over$blocked>0)>0,TRUE)
  # NA: no capacity; Inf: no limit; one ceiling per population
  none = project_year(N,rt,cap=list(class="adult",n=NA))
  expect_true(all(none$N[,2]<=10))
  expect_equal(sum(project_year(N,rt,cap=list(class="adult",n=Inf))$blocked),0)
  mix = project_year(N,rt,cap=list(class="adult",n=rep(c(10,Inf),each=P/2)))
  expect_equal(sum(mix$blocked[-(1:(P/2))]),0); expect_gt(sum(mix$blocked[1:(P/2)]),0)
  # several classes feeding the capped class share the room
  to = rbind(c(1,3),c(2,3),c(3,NA)); prob = rbind(c(0.5,0.5),c(0.5,0.5),c(1,0))
  three = rate_table(surv=rep(1,3),to=to,prob=prob)
  s = project_year(matrix(c(20,20,5),P,3,byrow=TRUE),three,cap=list(class=3,n=9))
  expect_true(all(s$N[,3]==9)); expect_equal(rowSums(s$N),rep(45,P))
  expect_true(near(s$N[,1]-s$N[,2],0))
  # an age class cannot be held back
  ur = rates_unroll(data.frame(fys=0.45,js1=0.75,as=0.96,f=1.5,dur1=3))
  expect_error(project_year(rep(5,4),ur,cap=list(class="age4",n=3)),"cannot stay in their class")
  expect_error(project_year(N,rt,cap=list(class="nope",n=3)),"no such class")
  expect_error(project_year(N,rt,cap=list(n=3)),"must be a list")
})

test_that("survival that depends on breeding", {
  rt = rate_table(surv=c(0.5,0.9),to=c(2,2),frac_repro=c(0,0.4),fec=2,fys=0.5,surv_repro=c(0.5,0.3))
  M = rate_matrix(rt)
  expect_equal(M[2,2],0.4*0.3+0.6*0.9)
  expect_equal(lambda_rates(rt),max(Re(eigen(M)$values)),tolerance=1e-12)
  expect_equal(rate_matrix(rt[1]),M)
  set.seed(6); P = 1e5
  y = project_year(cbind(rep(10,P),rep(30,P)),rt)
  mu = drop(M%*%c(10,30))
  expect_true(near(y$N[,1],mu[1])); expect_true(near(y$N[,2],mu[2]))
  # breeders that all die
  dead = rate_table(surv=c(0.5,1),to=c(2,2),frac_repro=c(0,0.4),fec=2,fys=0.5,surv_repro=c(0.5,0))
  d = project_year(cbind(rep(0,P),rep(30,P)),dead)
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
  y = project_year(N,rt,index=ix)
  expect_true(near(rowSums(y$N[1:(P/2),]),25)); expect_true(near(rowSums(y$N[-(1:(P/2)),]),45))
  expect_error(project_year(N,rt),"give 'index'")
  expect_error(project_year(N,rt,index=rep(3,P)),"per population")
  # no rate set for an empty population is fine; for an occupied one it is not
  N2 = N; N2[1:10,] = 0; ix2 = ix; ix2[1:10] = NA
  expect_equal(sum(project_year(N2,rt,index=ix2)$N[1:10,]),0)
  ix2[11] = NA
  expect_error(project_year(N2,rt,index=ix2),"population 11")
  # one population as a vector
  v = project_year(c(juv1=20,adult=10),aas1())
  expect_equal(names(v$N),c("juv1","adult"))
  expect_error(project_year(c(20.5,10),aas1()),"whole numbers")
  expect_error(project_year(c(20,10,1),aas1()),"one column per class")
  expect_error(project_year(c(20,10),matrix(0,2,2)),"rate table")
})

test_that("animals in a class with no survival and no breeding are reported", {
  ur = rates_unroll(data.frame(fys=0.45,js1=0.75,as=0.96,f=1.5,dur1=c(3,3),old_age=c(6,8),max_age=c(6,8)))
  N = matrix(0,2,8); N[,7] = 4
  expect_warning(project_year(N,ur),"4 animal")
  N[1,7] = 0
  expect_silent(project_year(N,ur))
})

test_that("many years: constant rates, a list, a function, a step after, what is kept", {
  rt = aas1(); set.seed(8); P = 3000
  N0 = cbind(juv1=rep(20,P),adult=rep(10,P))
  out = project_rates(N0,rt,years=15)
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
  set.seed(9); a = project_rates(N0,rt,years=4)
  set.seed(9); b = project_rates(N0,rep(list(rt),4),years=4)
  set.seed(9); d = project_rates(N0,function(year,N) rt,years=4)
  set.seed(9); e = project_rates(N0,function(year,N) list(rates=rt),years=4)
  expect_identical(a$N,b$N); expect_identical(a$N,d$N); expect_identical(a$N,e$N)
  # everything kept, or a summary
  set.seed(9); f = project_rates(N0,rt,years=4,keep="all")
  expect_equal(dim(f$kept),c(P,2,5)); expect_identical(f$kept[,,5],f$N); expect_identical(f$kept[,,1],N0*1)
  g = project_rates(N0,rt,years=4,keep=function(year,N) c(year,sum(N)))
  expect_length(g$kept,5); expect_equal(g$kept[[1]],c(0,30*P))
  # a step after each year: remove all juveniles
  h = project_rates(N0,rt,years=3,after=function(year,N){ N[,1] = 0; N })
  expect_equal(unname(h$totals[-1,1]),c(0,0,0))
  expect_error(project_rates(N0,rt,years=2,after=function(year,N) N/3),"whole numbers")
  expect_error(project_rates(N0,list(rt),years=2),"one rate table per year")
  expect_error(project_rates(N0,function(year,N) 1,years=2),"must return a rate table")
  expect_error(project_rates(N0,rt,years=0),"at least 1")
  expect_error(project_rates(N0,rt,years=2,keep="some"),"keep")
})

test_that("density and a ceiling through the rates function", {
  model = vital_rates(fys=0.45,js=0.75,as=0.96,f=~1.5*pmax(0,1-adults/30),dur=9)
  dd = function(year,N) rates_aas(model(data.frame(adults=N[,"adult"])))
  set.seed(10); P = 2000
  N0 = cbind(juv1=rep(20,P),adult=rep(10,P))
  out = project_rates(N0,dd,years=60)
  expect_lt(mean(out$N[,"adult"]),30); expect_gt(mean(out$N[,"adult"]),5)
  # rate sets for occupied populations only, and a ceiling that changes by year
  rt = aas1()
  occ = function(year,N){
    k = which(rowSums(N)>0); ix = rep(NA_integer_,nrow(N)); ix[k] = 1L
    list(rates=rt,index=ix,cap=list(class="adult",n=10+year))
  }
  N1 = N0; N1[1:50,] = 0
  o = project_rates(N1,occ,years=5,keep="all")
  expect_equal(sum(o$N[1:50,]),0)
  for(t in 1:5) expect_true(all(o$kept[,2,t+1]<=10+t))
})
