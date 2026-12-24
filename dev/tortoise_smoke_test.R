# Smoke test: the tortoise simulation as it is, against the same simulation with
# MPM::rates_aas() building the rates and MPM::project_year() making the yearly draw.
# Reads the tortoise folder only; everything it writes goes to 'out'.
# Rscript tortoise_smoke_test.R <out folder> [years] [seeds per parameter draw] [workers] [clim] [run] [draws] [first seed]
# clim: "nocc" (no climate change; needs no yearly climate layers, so any number of years) or "cc"
# (scenario 1, with climate change; only as many years as there are climate layers on this machine)
a = commandArgs(TRUE)
out = normalizePath(a[1],winslash="/",mustWork=FALSE); dir.create(out,recursive=TRUE,showWarnings=FALSE)
ny = if(length(a)>1) as.integer(a[2]) else 10L
nseed = if(length(a)>2) as.integer(a[3]) else 20L
nwork = if(length(a)>3) as.integer(a[4]) else 8L
clim = if(length(a)>4) a[5] else "nocc"
tdir = "E:/Dropbox/GopherTortoise/Analysis/PVA/Rcode"   # tortoise code
# a run folder with params.RData: smoke_dd3_d2 = dispersal type 2, density type 3; 12_15_26_smoke_d2 = density type 1
run  = if(length(a)>5) a[6] else "smoke_dd3_d2"
mpm  = "E:/GIT/MPM"
draws = if(length(a)>6) eval(parse(text=a[7])) else 1:2     # parameter draws
seed0 = if(length(a)>7) as.integer(a[8]) else 1L

setup = function(tdir,run,mpm,out,ny){
  setwd(tdir)
  ex = parse("001_00_simulation_functions_v3.R",keep.source=FALSE)
  isfun = vapply(ex,function(e) is.call(e) && as.character(e[[1]])%in%c("<-","=") && is.call(e[[3]]) && identical(e[[3]][[1]],as.name("function")),TRUE)
  for(e in ex[isfun]) eval(e,globalenv())
  suppressWarnings(suppressMessages(loadPackages()))
  suppressMessages(devtools::load_all(mpm,quiet=TRUE))
  load(file.path(run,"params.RData"),envir=globalenv())
  params$NYEARS <<- ny; params$BURNBRICK_DIR <<- file.path(out,"burnbricks")
  nyears <<- ny; bigfile <<- TRUE
  # the replicate function with the seed for chance events offset by 'seed_add'
  txt = deparse(doReplicate,width.cutoff=500)
  i = grep("set.seed(run_seed(scen, rep))",txt,fixed=TRUE); stopifnot(length(i)==1)
  txt[i] = sub("run_seed(scen, rep)","run_seed(scen, rep) + seed_add",txt[i],fixed=TRUE)
  doReplicate <<- eval(parse(text=txt),globalenv())
  tort_aas <<- do_aas_exact_vec; tort_proj <<- do.stoch.proj
  # MPM in their place: same arguments, same return values
  mpm_aas <<- function(js,as,f,t,...){
    rt = rates_aas(data.frame(fys=1,js1=js,as=as,f=f,dur1=t))
    structure(data.frame(stay=rt$surv[,1]*rt$prob[,1,1],mature=rt$surv[,1]*rt$prob[,1,2],fec=rt$fec[,2],adsurv=rt$surv[,2],lambda=rt$lambda_ref),rt=rt)
  }
  mpm_proj <<- function(juv,ad,rates,ceil=Inf){
    y = project_year(cbind(floor(juv),floor(ad)),attr(rates,"rt"),cap=list(class="adult",n=rep_len(ceil,length(juv))))
    events <<- events + c(sum(y$births),sum(y$recruits),sum(y$deaths),sum(y$blocked))
    unname(y$N)
  }
  invisible(TRUE)
}
one = function(version,draw,seed,scen,out){
  dir = file.path(out,sprintf("%s_d%d_s%d",version,draw,seed)); dir.create(dir,showWarnings=FALSE)
  poppath <<- dir; simspath_tmp <<- dir; seed_add <<- 1000L*seed; events <<- numeric(4)
  do_aas_exact_vec <<- if(version=="mpm") mpm_aas else tort_aas
  do.stoch.proj <<- if(version=="mpm") mpm_proj else tort_proj
  secs = doReplicate(params,run_name="unused",rep=draw,scen=scen,dispersal=TRUE,out_format="sparse")
  pop = readRDS(list.files(dir,"^poparray2",full.names=TRUE))
  tab = readRDS(list.files(dir,"^scenario",full.names=TRUE))
  yrcol = intersect(c("year","yr"),colnames(tab))[1]
  occ = as.vector(table(factor(tab[,yrcol],levels=0:params$NYEARS)))
  unlink(dir,recursive=TRUE)
  list(version=version,draw=draw,seed=seed,pop=unclass(pop)[,1:2],lost=attr(pop,"lost"),occ=occ,secs=secs,events=events)
}

setup(tdir,run,mpm,out,ny)
scen = if(clim=="nocc") which(params$allscenarios$clim_scenario==params$CLIM_NOCC)[1] else 1L
this = params$allscenarios[scen,]
cat("scenario",scen,":",paste(names(this),unlist(lapply(this,as.character)),sep="=",collapse=" "),"\n")
t0 = Sys.time()
# the saved burn multipliers cover three years: build the rest in 'out' (the function's own folder is fixed, so change it in a copy)
txt = deparse(precompute_urban_burn_mult,width.cutoff=500)
i = grep('out_dir <- "setup_files/urban_burn_mult"',txt,fixed=TRUE); stopifnot(length(i)==1)
txt[i] = sprintf('out_dir <- "%s"',file.path(out,"urban_burn_mult"))
params$URBAN_BURN_MULT_DIR = eval(parse(text=txt))(params,params$URBANIZATION_PROB[this$urb],params$SIM_START_YEAR+0:(ny-1))$URBAN_BURN_MULT_DIR
for(r in draws) make_burnbrick(params,this$clim_scenario,this$urb,r,"unused",folder=params$BURNBRICK_DIR,reuse=TRUE)
cat("burn series built in",round(difftime(Sys.time(),t0,units="secs")),"s\n")

library(parallel)
cl = makeCluster(nwork); clusterExport(cl,c("setup","one"))
invisible(clusterCall(cl,setup,tdir,run,mpm,out,ny))
jobs = expand.grid(version=c("tortoise","mpm"),draw=draws,seed=seed0-1L+1:nseed,stringsAsFactors=FALSE)
t0 = Sys.time()
res = clusterMap(cl,function(version,draw,seed,scen,out) tryCatch(one(version,draw,seed,scen,out),error=function(e) conditionMessage(e)),
                 jobs$version,jobs$draw,jobs$seed,MoreArgs=list(scen=scen,out=out),.scheduling="dynamic")
stopCluster(cl)
cat(nrow(jobs),"runs in",round(difftime(Sys.time(),t0,units="mins"),1),"min\n")
saveRDS(list(res=res,jobs=jobs,scenario=this,years=ny),file.path(out,"smoke_results.rds"))
bad = !vapply(res,is.list,TRUE); if(any(bad)){ cat(sum(bad),"runs failed; first message:\n",res[[which(bad)[1]]],"\n"); res = res[!bad] }

# compare: per parameter draw, mean and sd across seeds by year, and the difference in standard errors
v = vapply(res,function(x) x$version,""); d = vapply(res,function(x) x$draw,1)
cmp = function(get,label) for(dr in draws){
  A = sapply(res[v=="tortoise"&d==dr],get); B = sapply(res[v=="mpm"&d==dr],get)
  z = (rowMeans(B)-rowMeans(A))/sqrt(apply(A,1,var)/ncol(A)+apply(B,1,var)/ncol(B))
  cat(sprintf("\n%s, parameter draw %d (%d and %d runs)\n",label,dr,ncol(A),ncol(B)))
  print(round(data.frame(year=0:ny,tortoise=rowMeans(A),mpm=rowMeans(B),sd_tortoise=apply(A,1,sd),sd_mpm=apply(B,1,sd),z=z),2),row.names=FALSE)
}
cmp(function(x) x$pop[,1],"juveniles"); cmp(function(x) x$pop[,2],"adults")
cmp(function(x) x$occ,"occupied cells"); cmp(function(x) x$lost,"died for want of room")
s = sapply(res,function(x) x$secs[c("dispersal","projection","output")])
cat("\nseconds per run, tortoise:",round(rowMeans(s[,v=="tortoise"]),1),"; mpm:",round(rowMeans(s[,v=="mpm"]),1),"\n")
ev = sapply(res[v=="mpm"],function(x) x$events)
cat("MPM events per run (births, recruits, deaths, blocked):",round(rowMeans(ev)),"\n")
