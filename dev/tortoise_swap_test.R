# Swap test: the tortoise closure with do_aas_exact_vec() against the same closure with MPM::rates_aas().
# Reads the tortoise folder only; writes nothing there.
library(MPM)   # 0.3.0.9000 or later (branch pva-extension); or devtools::load_all()
suppressMessages({library(mvtnorm); library(popbio)})
tdir = "E:/Dropbox/GopherTortoise/Analysis/PVA/Rcode"   # tortoise code
run  = "12_17_26_long_d2_dd3"                            # a run folder with params.RData
src = file.path(tdir,"001_00_simulation_functions_v3.R")

# function definitions only, nothing else in the file is run
ex = parse(src,keep.source=FALSE)
isfun = vapply(ex,function(e) is.call(e) && as.character(e[[1]])%in%c("<-","=") && is.call(e[[3]]) && identical(e[[3]][[1]],as.name("function")),TRUE)
tort = new.env(); for(e in ex[isfun]) eval(e,tort)
load(file.path(tdir,run,"params.RData"),envir=tort)
params = tort$params

# rate table -> the tortoise model's five columns
aas_cols = function(rt) data.frame(stay=rt$surv[,1]*rt$prob[,1,1], mature=rt$surv[,1]*rt$prob[,1,2],
                                   fec=rt$fec[,2]*rt$fys[,1], adsurv=rt$surv[,2], lambda=rt$lambda_ref)
assign("aas_cols",aas_cols,tort)

# the same closure with one line changed
txt = deparse(tort$GenerateMatrixSampler,width.cutoff=500)
old = grep("do_aas_exact_vec",txt); stopifnot(length(old)==1)
txt[old] = sub("do_aas_exact_vec\\(.*\\)\\)$",
  "aas_cols(MPM::rates_aas(data.frame(fys = thisPHI_H, js1 = thisPHI_J, as = thisPHI_A, f = thisPR * thisCS * thisNS * thisHS * thisPF, dur1 = thisMA))))",txt[old])
cat("changed line:\n",txt[old],"\n")
tort$GenerateMatrixSampler_mpm = eval(parse(text=txt),tort)

clim = function(n){
  d = as.data.frame(matrix(0,n,length(params$clim_var_names),dimnames=list(NULL,params$clim_var_names)))
  d$baseT = runif(n,16,25); d$mn_ann_temp_diff = runif(n,0,5); d$june_diff = runif(n,0,6); d$apr_may_diff = runif(n,0,6)
  d
}
scens = params$allscenarios
cat("scenarios:",nrow(scens),"; r_boost levels:",paste(unique(scens$r_boost),collapse=","),"\n")
pick = unique(c(1,match(unique(scens$r_boost),scens$r_boost)))

res = NULL
for(scen in pick) for(rep in 1:15){
  set.seed(tort$param_draw_seed(params,scen,rep))
  tp = tort$sample_params(params,baseline=FALSE)
  a = tort$GenerateMatrixSampler(tp,params$NSTAGES,params$ST_NAMES,params$paraminfo,scens[scen,])
  b = tort$GenerateMatrixSampler_mpm(tp,params$NSTAGES,params$ST_NAMES,params$paraminfo,scens[scen,])
  set.seed(rep); cv = clim(20000)
  ra = a(cv,rates=TRUE); rb = b(cv,rates=TRUE)
  juv = rpois(20000,30); ad = rpois(20000,10)
  set.seed(1); pa = tort$do.stoch.proj(juv,ad,ra,ceil=15)
  set.seed(1); pb = tort$do.stoch.proj(juv,ad,rb,ceil=15)
  res = rbind(res,data.frame(scen=scen,rep=rep,maxdiff=max(abs(as.matrix(ra)-as.matrix(rb))),
                             lam_lo=min(ra$lambda),lam_hi=max(ra$lambda),same_draws=identical(pa,pb),cells_differ=sum(rowSums(pa!=pb)>0)))
}
print(summary(res$maxdiff)); cat("largest difference in any rate:",max(res$maxdiff),"\n")
cat("lambda range over all draws:",range(res$lam_lo,res$lam_hi),"\n")
cat("projection draws identical in",sum(res$same_draws),"of",nrow(res),"runs; cells differing:",sum(res$cells_differ),"of",nrow(res)*20000,"\n")

# full size and speed, one replicate
set.seed(tort$param_draw_seed(params,1,1)); tp = tort$sample_params(params,baseline=FALSE)
a = tort$GenerateMatrixSampler(tp,params$NSTAGES,params$ST_NAMES,params$paraminfo,scens[1,])
b = tort$GenerateMatrixSampler_mpm(tp,params$NSTAGES,params$ST_NAMES,params$paraminfo,scens[1,])
set.seed(9); cv = clim(327017)
ta = system.time(for(i in 1:5) ra<-a(cv,rates=TRUE))[3]/5; tb = system.time(for(i in 1:5) rb<-b(cv,rates=TRUE))[3]/5
cat("327,017 cells: tortoise",round(ta,2),"s; with rates_aas()",round(tb,2),"s; max difference",max(abs(as.matrix(ra)-as.matrix(rb))),"\n")
rt = MPM::rates_aas(data.frame(fys=1,js1=ra$stay+ra$mature,as=ra$adsurv,f=ra$fec,dur1=pmax(params$paraminfo$MA$ma_min,pmin(params$paraminfo$MA$ma_max,round(tp$MA$ma_intercept_mn$this+tp$MA$ma_tempeff_mn$this*(cv$baseT+cv$mn_ann_temp_diff))))))
cat("lambda_from_rates() against the tortoise lambda column:",max(abs(lambda_from_rates(rt)-ra$lambda)),"\n")
# one cell through the single-matrix path of the original closure
m = a(cv[1,],rates=FALSE)
cat("one cell, MPM::do_aas() matrix against rate_matrix():",max(abs(unname(m)-unname(rate_matrix(rt,1)))),"\n")
