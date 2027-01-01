near = function(x,mu,z=5) abs(mean(x)-mu) <= z*sd(x)/sqrt(length(x)) + 1e-9

test_that("move_year() conserves animals and follows the probabilities", {
  N = rbind(lake=c(juv=0,adult=2000),creek=c(juv=5000,adult=400),fork=c(juv=3000,adult=0))
  mv = data.frame(from=c("creek","creek","fork","fork"),to=c("lake",NA,"lake","creek"),
                  class=c("juv","adult",NA,"juv"),prob=c(0.2,0.1,0.3,0.1))
  set.seed(1)
  r = replicate(2000,{m = move_year(N,mv); c(m$N,m$lost,sum(m$moved)+sum(m$lost))})
  expect_true(all(r[13,]==sum(N)))
  ex = rbind(lake=c(0.2*5000+0.3*3000,2000),creek=c(0.8*5000+0.1*3000,0.9*400),fork=c(0.6*3000,0))
  for(i in 1:6) expect_true(near(r[i,],ex[i]))
  expect_true(near(r[6+2+3,],40)); expect_equal(sum(r[6+c(1,2,3,4,6),]),0)   # only creek adults are lost
  expect_equal(var(r[2,]),5000*0.2*0.8+3000*0.1*0.9+3000*0.6*0.4*0+3000*0.1*0.9*0,tolerance=0.15)   # creek juveniles: 4000 stay + arrivals from fork
  m = move_year(N,mv)
  expect_equal(dimnames(m$moved),list(from=rownames(N),to=rownames(N),class=colnames(N)))
  expect_equal(unname(m$N),unname(apply(m$moved,c(2,3),sum))); expect_equal(dimnames(m$N),dimnames(N))
  expect_equal(unname(rowSums(m$moved,dims=1)+rowSums(m$lost)),unname(rowSums(N)))
})

test_that("the array form of 'move' is the same step, and inputs are checked", {
  N = rbind(a=c(100,50),b=c(80,0)); colnames(N) = c("x","y")
  A = array(0,c(2,2,2)); A[1,,1] = c(0.7,0.2); A[1,,2] = c(1,0); A[2,,1] = c(0.5,0.5); A[2,,2] = c(0,1)
  set.seed(2); r = replicate(4000,{m = move_year(N,A); c(m$N[,1],m$lost[1,1])})
  expect_true(near(r[1,],70+40)); expect_true(near(r[2,],20+40)); expect_true(near(r[3,],10))
  df = data.frame(from=c(1,1,2),to=c(2,NA,1),class=c(1,1,1),prob=c(0.2,0.1,0.5))
  set.seed(3); q = replicate(4000,move_year(N,df)$N[,1])
  expect_true(near(q[1,],110)); expect_equal(var(q[1,]),var(r[1,]),tolerance=0.15)
  expect_identical(move_year(N,df[0,])$N,N)     # no routes: nothing moves
  expect_error(move_year(N,data.frame(from="a",to="c",prob=0.1)),"no such population")
  expect_error(move_year(N,data.frame(from="a",to="b",class="z",prob=0.1)),"no such class")
  expect_error(move_year(N,data.frame(from="a",to="a",prob=0.1)),"different 'from' and 'to'")
  expect_error(move_year(N,data.frame(from="a",to=c("b",NA),prob=c(0.6,0.6))),"more than 1")
  expect_error(move_year(N,data.frame(from="a",to=c("b","b"),class=c(NA,"x"),prob=0.1)),"listed twice")
  expect_error(move_year(N,data.frame(from="a",to="b",prob=1.2)),"between 0 and 1")
  expect_error(move_year(N+0.5,df),"whole numbers")
  expect_error(move_year(N,A[,,1]),"data frame of routes, or an array")
  expect_error(move_year(N,A+0.2),"more than 1")
})

test_that("first-year survival as named steps: same model, with the young counted after each step", {
  to = rbind(c(1,2),c(2,NA))
  a = rate_table(surv=c(0.5,0.8),to=to,prob=rbind(c(0.6,0.4),c(1,0)),frac_repro=c(0,1),fec=40,fys=0.3*0.2)
  b = rate_table(surv=c(0.5,0.8),to=to,prob=rbind(c(0.6,0.4),c(1,0)),frac_repro=c(0,1),fec=40,fys_steps=c(hatch=0.3,age1=0.2))
  expect_equal(unname(b$fys[1,1]),0.06); expect_equal(colnames(b$fys_steps),c("hatch","age1"))
  expect_equal(rate_matrix(b),rate_matrix(a)); expect_equal(lambda_from_rates(b),lambda_from_rates(a)); expect_equal(r0_from_rates(b),r0_from_rates(a))
  expect_error(rate_table(surv=c(0.5,0.8),to=to,prob=rbind(c(0.6,0.4),c(1,0)),frac_repro=c(0,1),fec=40,fys=0.1,fys_steps=c(0.3,0.2)),"product of 'fys_steps'")
  expect_error(rate_table(surv=c(0.5,0.8),to=to,prob=rbind(c(0.6,0.4),c(1,0)),fys_steps=c(0.3,1.2)),"'fys_steps' must be between 0 and 1")
  expect_output(print(b),"first-year survival in steps: hatch, age1")
  set.seed(4); P = 1e5; N = matrix(c(20,10),P,2,byrow=TRUE)
  ya = project_step(N,a); yb = project_step(N,b)
  expect_null(ya$steps); expect_equal(colnames(yb$steps),c("hatch","age1"))
  expect_true(all(yb$steps[,1]<=yb$births)); expect_true(all(yb$steps[,2]<=yb$steps[,1]))
  expect_equal(unname(yb$steps[,2]),unname(rowSums(yb$recruits)))
  expect_true(near(yb$steps[,1],400*0.3)); expect_true(near(yb$recruits[,1],24)); expect_true(near(ya$recruits[,1],24))
  expect_equal(var(yb$recruits[,1]),var(ya$recruits[,1]),tolerance=0.03)
  # several rate sets, two newborn classes, subsetting
  d = rate_table(surv=matrix(0.7,3,2),to=to,prob=rbind(c(0.6,0.4),c(1,0)),frac_repro=c(0,1),fec=10,born_into=1:2,born_share=c(0.5,0.5),
                 fys_steps=cbind(egg=c(0.5,0.4,0.3),fry=c(0.5,0.5,0.5)))
  expect_equal(unname(d$fys),cbind(c(.25,.2,.15),c(.25,.2,.15))); expect_equal(unname(d[2:3]$fys_steps[,1]),c(0.4,0.3))
  set.seed(5); y = project_step(matrix(c(0,30),P,2,byrow=TRUE),d,index=rep(1:3,length.out=P))
  for(i in 1:3) expect_true(near(rowSums(y$recruits)[seq(i,P,3)],300*c(.25,.2,.15)[i]))
  pr = project_from_rates(matrix(c(20,10),50,2,byrow=TRUE),b,years=5)
  expect_equal(colnames(pr$events),c("breeders","births","recruits","deaths","blocked","hatch","age1"))
  expect_equal(unname(pr$events[,"age1"]),unname(pr$events[,"recruits"]))
})

test_that("a made-up lake and stream model: recruits placed in reaches, fish moving to the lake", {
  # classes: small and large females, small and large males; lake fish breed, stream fish do not here
  cl = c("F1","F2","M1","M2"); to = rbind(c(1,2),c(2,NA),c(3,4),c(4,NA))
  pr = array(0,c(2,4,2)); pr[1,,] = rbind(c(0.4,0.6),c(1,0),c(0.5,0.5),c(1,0)); pr[2,,] = rbind(c(0.8,0.2),c(1,0),c(0.8,0.2),c(1,0))
  rt = rate_table(surv=rbind(c(0.5,0.7,0.5,0.6),c(0.4,0.5,0.4,0.5)),to=to,prob=pr,
                  frac_repro=rbind(c(0,0.6,0,0.6),0),fec=rbind(c(0,300,0,0),0),
                  fys_steps=rbind(c(hatch=0.2,age1=0.1),c(0.2,0.1)),born_into=c(1,3),born_share=c(0.5,0.5),classes=cl,
                  surv_repro=rbind(c(0.5,0.5,0.5,0.4),c(0.4,0.5,0.4,0.5)))
  pops = c("lake","upper","lower"); index = c(1,2,2)
  N0 = rbind(c(100,200,100,150),c(300,40,300,40),c(200,20,200,20)); dimnames(N0) = list(pops,cl)
  place = data.frame(from="lake",to=c("upper","lower"),prob=c(0.6,0.4))                  # young are born in the reaches
  leave = data.frame(from=c("upper","lower"),to="lake",class=rep(c("F1","M1"),each=2),prob=0.25)   # small fish move down to the lake
  after = function(year,N,y){
    rec = N*0; rec[,colnames(y$recruits)] = y$recruits
    move_year(N-rec,leave)$N + move_year(rec,place)$N
  }
  set.seed(6)
  r = replicate(3000,{y = project_step(N0,rt,index=index); c(after(1,y$N,y),sum(y$N))})
  expect_true(all(colSums(r[1:12,])==r[13,]))     # movement neither adds nor removes fish
  # expected numbers: survivors by population, small fish moved down, lake recruits placed in the reaches
  S = sapply(1:3,function(i) rate_matrix(rt,index[i],parts=TRUE)$U %*% N0[i,])       # class x population
  rec = sum(rate_matrix(rt,1,parts=TRUE)$F %*% N0[1,])/2                              # per sex
  ex = t(S); small = c(1,3)
  ex[1,small] = ex[1,small] + 0.25*(ex[2,small]+ex[3,small]); ex[2:3,small] = 0.75*ex[2:3,small]
  ex[2,small] = ex[2,small] + 0.6*rec; ex[3,small] = ex[3,small] + 0.4*rec
  for(i in 1:12) expect_true(near(r[i,],ex[i]))
  out = project_from_rates(N0,rt,years=15,index=index,after=after)
  expect_equal(dim(out$totals),c(16L,4L)); expect_true(all(out$events[,"hatch"]<=out$events[,"births"]))
  expect_error(project_from_rates(N0,rt,years=2,index=index,after=function(year,N,y) N[1:2,]),"'after' must return")
})
