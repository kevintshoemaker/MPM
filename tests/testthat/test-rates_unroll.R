# Vectorised unrolled builder ---------------------------------

# do_unroll() for row i of a rate data frame
unroll_one <- function(d,i,fec_age=NULL){
  k = length(grep("^js[0-9]+$",names(d))); g = function(p) unlist(d[i,p],use.names=FALSE)
  js = data.frame(mean=g(paste0("js",1:k)))
  if(any(paste0("js",1:k,"_min")%in%names(d))) js$min = as.numeric(sapply(paste0("js",1:k,"_min"),function(cn) if(cn%in%names(d)) d[i,cn] else NA))
  as = data.frame(mean=d$as[i]); if("max_age"%in%names(d)){ as$old_age = d$old_age[i]; as$max_age = d$max_age[i] }
  t = data.frame(dur=g(paste0("dur",1:k)))
  if("dur1_min"%in%names(d)){ t$min = g(paste0("dur",1:k,"_min")); t$max = g(paste0("dur",1:k,"_max"))
    if("dur1_sd"%in%names(d)) t$sd = g(paste0("dur",1:k,"_sd")) }
  f = if(is.null(fec_age)) d$f[i] else data.frame(age=fec_age$age,fec=fec_age$fec*d$f[i])
  suppressWarnings(do_unroll(d$fys[i],js,as,f,t))
}

# largest difference between rate set i and do_unroll(), allowing for the padding to a common size
pad_diff <- function(rt,i,m,max_age=NULL){
  M = unname(rate_matrix(rt,i)); a = nrow(m); A = nrow(M)
  if(a==A) return(max(abs(M-m)))
  if(!is.null(max_age)) return(max(abs(M[1:a,1:a]-m),abs(M[,-(1:a)]),abs(M[-(1:a),])))
  # no maximum age: the last class of do_unroll() is spread over ages a..A
  lead = max(abs(M[1:a,1:(a-1)]-m[,1:(a-1)]),abs(M[-(1:a),1:(a-1)]))
  tail = max(abs(M[1,a:A]-m[1,a]),abs(M[cbind((a+1):A,a:(A-1))]-m[a,a]),abs(M[A,A]-m[a,a]))
  max(lead,tail,abs(lambda_mpm(M)-lambda_mpm(m)))
}

test_that("the tortoise grid in one call equals do_unroll() row by row", {
  g = expand.grid(fys=0.13,js1=seq(0.70,0.85,0.05),as=c(0.95,0.97,0.99),f=c(0.2,0.85,2,5,15),dur1=6:23)
  rt = rates_unroll(g)
  expect_equal(dim(rt$surv),c(1080,24))
  expect_lt(max(sapply(1:1080,function(i) pad_diff(rt,i,unroll_one(g,i)))),1e-12)
  g2 = transform(g,old_age=120,max_age=120)
  rt2 = rates_unroll(g2)
  expect_equal(dim(rt2$surv),c(1080,120))
  expect_lt(max(sapply(1:1080,function(i) max(abs(unname(rate_matrix(rt2,i))-unroll_one(g2,i))))),1e-12)
  lam = sapply(c(1,500,1080),function(i) lambda_mpm(rate_matrix(rt2,i)))
  expect_equal(lam,sapply(c(1,500,1080),function(i) lambda_mpm(unroll_one(g2,i))),tolerance=1e-12)
})

test_that("ramps, several stages, non-integer and variable durations", {
  set.seed(11); n = 150
  d = data.frame(fys=runif(n,.05,.9),js1=runif(n,.3,.9),js2=runif(n,.4,.95),as=runif(n,.5,.99),f=runif(n,0,6),
                 dur1=sample(c(2,3,4.5,6),n,TRUE),dur2=sample(c(1,2.25,5),n,TRUE))
  expect_lt(max(sapply(1:n,function(i) pad_diff(rates_unroll(d),i,unroll_one(d,i)))),1e-12)
  dr = transform(d,js1_min=ifelse(runif(n)<.4,NA,js1*runif(n,.3,.9)),js2_min=NA_real_)
  rr = rates_unroll(dr)
  expect_lt(max(sapply(1:n,function(i) pad_diff(rr,i,unroll_one(dr,i)))),1e-12)
  dv = transform(d,dur1=round(dur1),dur2=round(dur2))
  dv = transform(dv,dur1_min=pmax(1,dur1-2),dur1_max=dur1+3,dur2_min=dur2,dur2_max=dur2+2,
                 dur1_sd=ifelse(runif(n)<.5,NA,1),dur2_sd=NA_real_,js1_min=0.2)
  rv = suppressWarnings(rates_unroll(dv))
  expect_lt(max(sapply(1:n,function(i) pad_diff(rv,i,unroll_one(dv,i)))),1e-12)
})

test_that("senescence, differing maximum ages and fecundity by age", {
  set.seed(5); n = 80
  d = data.frame(fys=runif(n,.05,.9),js1=runif(n,.3,.9),as=runif(n,.5,.99),f=runif(n,0,6),dur1=sample(3:9,n,TRUE),
                 dur1_min=2,dur1_max=12)
  d$max_age = sample(20:45,n,TRUE); d$old_age = d$max_age-sample(0:6,n,TRUE)
  fa = data.frame(age=c(5,15,30),fec=c(0.5,1,0.8))
  rt = suppressWarnings(rates_unroll(d,fa))
  expect_equal(ncol(rt$surv),max(d$max_age))
  expect_lt(max(sapply(1:n,function(i) pad_diff(rt,i,unroll_one(d,i,fa),d$max_age[i]))),1e-12)
  d0 = d[c("fys","js1","as","f","dur1")]
  r0 = rates_unroll(d0,fa)
  expect_equal(ncol(r0$surv),30)
  expect_lt(max(sapply(1:n,function(i) pad_diff(r0,i,unroll_one(d0,i,fa)))),1e-12)
  r1 = rates_unroll(d0,data.frame(age=4,fec=2))
  expect_lt(max(sapply(1:n,function(i) pad_diff(r1,i,unroll_one(d0,i,data.frame(age=4,fec=2))))),1e-12)
})

test_that("warnings and invalid inputs", {
  d = data.frame(fys=0.5,js1=0.8,as=0.9,f=1,dur1=c(6,6,9),dur1_min=c(6,6,6),dur1_max=c(8,8,12))
  expect_warning(rates_unroll(d),"2 rate set\\(s\\) ask for a spread")
  b = data.frame(fys=0.5,js1=0.8,as=0.9,f=1,dur1=4)
  expect_error(rates_unroll(transform(b,dur1_min=2)),"minimum and a maximum")
  expect_error(rates_unroll(transform(b,dur1_min=5,dur1_max=8)),"must lie between")
  expect_error(rates_unroll(transform(b,max_age=30)),"go together")
  expect_error(rates_unroll(transform(b,old_age=3,max_age=4)),"greater than the total duration")
  expect_error(rates_unroll(transform(b,old_age=31,max_age=30)),"whole numbers")
  expect_error(rates_unroll(transform(b,js1_min=1.5)),"ramp")
  expect_error(rates_unroll(b,data.frame(age=1.5,fec=1)),"fec_age")
  expect_error(rates_unroll(b[-5]),"matching")
})
