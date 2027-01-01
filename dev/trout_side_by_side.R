# Side-by-side test: the trout simulator against MPM ---------------------------------
#
# Reads the trout project's code (never writes to it) and uses only its MADE-UP inputs
# (tests/testthat/helper-synthetic.R there). No Summit Lake data or estimates are read.
#
#   A  the simulator as it is
#   B  the simulator with its yearly steps replaced by MPM's, by name: project_rates() and
#      stream3_year() call project_step(); rates_to_matrix() calls rate_matrix()
#   C  the model rebuilt with MPM: one rate table over lake and stream classes,
#      project_from_rates() with a rates function, move_year() in the 'after' step
#
# A and B run the full scenario (random water years, dry reaches, harvest). C is compared
# with A on fixed water years, so that only chance among fish differs.
#
# Rscript dev/trout_side_by_side.R [runs] [years] [trout folder] [seed offset]

args = commandArgs(TRUE)
R = if(length(args)>0) as.integer(args[1]) else 300
NY = if(length(args)>1) as.integer(args[2]) else 25
lct = if(length(args)>2) args[3] else "E:/GIT/LCT_PVA"
off = if(length(args)>3) as.integer(args[4]) else 0
mpm_dir = getwd()

suppressPackageStartupMessages(devtools::load_all(mpm_dir,quiet=TRUE))
setwd(file.path(lct,"tests","testthat")); source("helper-synthetic.R"); setwd(mpm_dir)

# MPM in place of the simulator's yearly steps ---------------------------------

# lct_rates() repeats a destination where a class cannot grow further (the largest class lists
#   itself three times); a rate table lists each destination once
once = function(r){
  for(cl in seq_len(nrow(r$to))) for(d in 2:ncol(r$to)){
    first = match(r$to[cl,d],r$to[cl,seq_len(d-1)])
    if(!is.na(first)){ r$prob[cl,first] = r$prob[cl,first] + r$prob[cl,d]; r$prob[cl,d] = 0; r$to[cl,d] = NA }
  }
  r
}
as_table = function(r){
  r = once(r)
  MPM::rate_table(surv=r$surv,to=r$to,prob=r$prob,frac_repro=r$frac_repro,fec=r$fec,
                  fys_steps=c(hatch=r$hatch,phi0=r$phi0),born_into=r$born_into,
                  born_share=r$born_share,classes=r$classes)
}

lake_year_mpm = function(n,r){
  rt = as_table(r)
  y = MPM::project_step(floor(n),rt)
  new = y$N*0; new[r$born_into] = y$recruits[1,]
  grew1 = y$N*0
  for(cl in r$born_into) for(d in which(rt$to[cl,]!=cl)) grew1[rt$to[cl,d]] = grew1[rt$to[cl,d]] + y$survivors[1,cl,d]
  list(old=y$N-new,new=new,tally=list(deaths=y$deaths[1,],spawners=y$breeders[1,],eggs=y$births,
                                      hatched=unname(y$steps[1,"hatch"]),grew1=grew1))
}

# slots 1-4 per sex, then a class per sex for fish leaving for the lake
stream_table = function(s3,phi0,adj=0,spawn_on=1,nf=4){
  sy = plogis(qlogis(s3$surv_young)+adj); sr = plogis(qlogis(s3$surv_res)+adj)
  C = 2*nf+2; to = matrix(NA,C,2); prob = matrix(0,C,2); surv = numeric(C)
  out = c(s3$out_yoy,s3$out_old,s3$out_old2)
  for(sx in 0:1){
    k = sx*nf
    to[k+1:3,] = cbind(2*nf+1+sx,k+2:4); prob[k+1:3,] = cbind(out,1-out); surv[k+1:3] = c(phi0,sy,sy)
    to[k+4,1] = k+4; prob[k+4,1] = 1; surv[k+4] = sr
  }
  to[2*nf+1:2,1] = 2*nf+1:2; prob[2*nf+1:2,1] = 1
  fr = numeric(C); fr[nf] = min(1,s3$spawn_res*spawn_on)
  MPM::rate_table(surv=surv,to=to,prob=prob,frac_repro=fr,fec=LCTfecundity(s3$res_len),fys=1,born_into=1L)
}
stream_year_mpm = function(n,s3,phi0,adj=0,spawn_on=1,nf=4){
  y = MPM::project_step(c(floor(n),0,0),stream_table(s3,phi0,adj,spawn_on,nf))
  stay = y$N[1:(2*nf)]; stay[1] = 0
  list(stay=stay,leave=y$N[2*nf+1:2],eggs=y$births)
}

swapped = new.env(parent=globalenv())
swapped$project_rates = lake_year_mpm
swapped$stream3_year = stream_year_mpm
swapped$rates_to_matrix = function(r) MPM::rate_matrix(as_table(r))
sim_mpm = simulatePopulation; environment(sim_mpm) = swapped

# Scenario (all values made up) ---------------------------------

s = synthetic_setup(nyears=NY,streamspawn=1)
s$scenario$stream3 = list(crowd=4,crowd_ref=4e5,cap=60000)
s$scenario$entry_limit = list(K=700,form="bh")
s$scenario$early_mult = 3
s$scenario$harvest = TRUE; s$scenario$harvest_amt = 25; s$scenario$harvest_pause_below = 150
s$scenario$nc_share = 0.1
full = s; full$streaminfo$fracdry = c(0,0.2,0.2,0,0)

groups = function(o){
  nf = 4; lk = o[,,1]; st = apply(o[,,-1,drop=FALSE],1:2,sum)
  cbind(lake_big=rowSums(lk[,c(3:4,nf+3:4)]),lake_mid=rowSums(lk[,c(2,nf+2)]),lake_small=rowSums(lk[,c(1,nf+1)]),
        stream_fry=rowSums(st[,c(1,nf+1)]),stream_young=rowSums(st[,c(2:3,nf+2:3)]),stream_res=rowSums(st[,c(4,2*nf)]),
        lower=rowSums(o[,,2]),forks=rowSums(o[,,3])+rowSums(o[,,4]))
}
run = function(f,R,seed0) simplify2array(lapply(seq_len(R),function(i){ set.seed(off+seed0+i); groups(f(i)) }))   # year x group x run
compare = function(a,b,label){
  ma = apply(a,1:2,mean); mb = apply(b,1:2,mean)
  se = sqrt(apply(a,1:2,var)/dim(a)[3] + apply(b,1:2,var)/dim(b)[3])
  z = (mb-ma)/se; z[se==0] = 0; z = z[-1,]
  sdr = (apply(b,1:2,sd)/apply(a,1:2,sd))[-1,]
  last = dim(a)[1]
  cat("\n",label,"\n",sep="")
  print(round(rbind(mean_first=ma[last,],mean_second=mb[last,],largest_z=apply(abs(z),2,max),
                    share_z_over_2=colMeans(abs(z)>2),sd_ratio_median=apply(sdr,2,median,na.rm=TRUE)),2))
  w = which(abs(z)==max(abs(z)),arr.ind=TRUE)[1,]
  cat("largest |z| over all years and groups: ",round(max(abs(z)),2)," (year ",w[1],", ",colnames(z)[w[2]],"); share over 2: ",round(mean(abs(z)>2),3),"\n",sep="")
  invisible(z)
}

# A against B: the full scenario ---------------------------------

tA = system.time(A <- run(function(i) simulatePopulation(full$params,full$thispar,full$scenario,full$streaminfo,full$hydrocontrols),R,1000))
tB = system.time(B <- run(function(i) sim_mpm(full$params,full$thispar,full$scenario,full$streaminfo,full$hydrocontrols),R,5000))
A2 = run(function(i) simulatePopulation(full$params,full$thispar,full$scenario,full$streaminfo,full$hydrocontrols),R,9000)
cat("runs: ",R,"; years: ",NY,"\n",sep="")
cat("seconds per run: simulator ",round(tA[3]/R,3),"; with MPM's steps ",round(tB[3]/R,3),"\n",sep="")
compare(A,A2,"Simulator against itself, other seeds (what chance alone gives)")
compare(A,B,"A against B: simulator, and simulator with MPM's yearly steps")

# C: the model rebuilt with MPM, fixed water years ---------------------------------

set.seed(77)
covseries = cbind(lakelevel=1500+rnorm(NY,0,2),streamflow=pmax(20,50+rnorm(NY,0,20)))
nye = length(s$thispar$PHI$lakesurv_year_raneff$this)
yearindex = sample(nye,NY,replace=TRUE)
simA = function(i) simulatePopulation(s$params,s$thispar,s$scenario,s$streaminfo,s$hydrocontrols,covseries=covseries,yearindex=yearindex)

mpm_model = function(s,covseries,yearindex){
  params = s$params; tp = s$thispar; sc = s$scenario; si = s$streaminfo; hc = s$hydrocontrols
  nf = 4; nr = params$NPOPS-1; pops = params$POP_NAMES
  s3 = stream3_settings(sc$stream3)
  cls = c(params$ST_NAMES,paste0(rep(c("F_","M_"),each=nf),c("fry","y2","y3","res")))
  Lk = 1:(2*nf); fry = 2*nf+c(1,nf+1); older = 2*nf+c(2:nf,nf+2:nf); C = 4*nf
  pm = si$spawnfrac/sum(si$spawnfrac)
  mcr = if(is.null(s3$crowd)) 1 else max(1,s3$crowd)
  crowdf = function(x) if(mcr<=1) 1 else mcr/(1+(mcr-1)*x)
  adultfrac = sum(params$INITDIST$lake[c(2:nf,nf+2:nf)])
  maxlake = params$paraminfo$ABUND$maxabund_lake/adultfrac
  std = function(yr) c(lakelevel=as.numeric(standardize(covseries[yr,"lakelevel"],"lakelev")),streamflow=as.numeric(standardize(covseries[yr,"streamflow"],"flow")),
                       ncshare=if(is.null(sc$nc_share)) 0 else sc$nc_share)
  cov0 = c(lakelevel=as.numeric(standardize(hc$initlevel[1],"lakelev")),streamflow=as.numeric(standardize(hc$initlevel[2],"flow")))
  bad = lct_rates(params,tp,sc,si,cov0,"lake",1,0)
  while(lambda_from_rates(as_table(bad))>1) bad$fec = bad$fec*0.6
  yre = tp$PHI$lakesurv_year_raneff$this

  # destinations: lake classes as in the simulator; a stream fish leaves (for the lake's smallest class) or moves up a slot
  to = matrix(NA,C,3); to[Lk,] = once(bad)$to
  for(sx in 0:1){ k = 2*nf+sx*nf; to[k+1:3,1:2] = cbind(1+sx*nf,k+2:4); to[k+4,1] = k+4 }

  rates = function(year,N){
    cv = std(year); ye = (yearindex[year]-0.5)/nye
    r = lct_rates(params,tp,sc,si,cv,"lake",1,ye)
    if(sum(N[1,c(3:nf,nf+3:nf)])>maxlake || covseries[year,"lakelevel"]<hc$minlevel[1]) r = bad
    adj = s3$flow_eff*cv[["streamflow"]] + (if(is.null(sc$yeff_early)) 1 else sc$yeff_early)*yre[min(length(yre),floor(ye*length(yre))+1)]
    sy = plogis(qlogis(s3$surv_young)+adj); sr = plogis(qlogis(s3$surv_res)+adj)
    out = c(s3$out_yoy,s3$out_old,s3$out_old2)
    surv = fr = fec = matrix(0,nr+1,C); prob = array(0,c(nr+1,C,3)); prob[,,1] = 1
    surv[1,Lk] = r$surv; fr[1,Lk] = r$frac_repro; fec[1,Lk] = r$fec; prob[1,Lk,] = once(r)$prob
    for(t in 1:nr){
      phi = r$phi0
      if(mcr>1) phi = min(0.9,phi*crowdf(sum(N[t+1,fry])/max(1,s3$crowd_ref*pm[t])))
      for(sx in 0:1){ k = 2*nf+sx*nf
        surv[t+1,k+1:4] = c(phi,sy,sy,sr); prob[t+1,k+1:3,1] = out; prob[t+1,k+1:3,2] = 1-out }
      fr[t+1,3*nf] = min(1,s3$spawn_res*(sc$streamspawn>0)*si$streamspawn[t]); fec[t+1,3*nf] = LCTfecundity(s3$res_len)
    }
    rate_table(surv=surv,to=to,prob=prob,frac_repro=fr,fec=fec,fys=r$hatch,born_into=fry,born_share=r$born_share,classes=cls)
  }

  # fry of lake spawners go to the reaches; stream fish bound for the lake go there
  use = which(pm>0); pu = pm[use]; pu[length(pu)] = 1-sum(pu[-length(pu)])
  routes = rbind(expand.grid(from="lake",to=pops[use+1],class=cls[fry],stringsAsFactors=FALSE),
                 expand.grid(from=pops[-1],to="lake",class=cls[c(1,nf+1)],stringsAsFactors=FALSE))
  routes$prob = c(rep(pu,2),rep(1,2*nr))
  el = sc$entry_limit; bigc = c(2:nf,nf+2:nf)
  harv = which(params$ST_STAGES %in% 3:4)
  after = function(year,N,y){
    N = move_year(N,routes)$N
    for(t in 1:nr){ capr = s3$cap*pm[t]       # ceiling on stream fish past their first year
      if(!is.null(s3$cap) && sum(N[t+1,older])>capr) N[t+1,older] = rbinom(length(older),N[t+1,older],capr/sum(N[t+1,older])) }
    grew = numeric(C)                          # lake fish that grew out of the smallest class this year
    for(cl in c(1,nf+1)) for(d in which(to[cl,]!=cl)) grew[to[cl,d]] = grew[to[cl,d]] + y$survivors[1,cl,d]
    supply = sum(grew[bigc])
    if(!is.null(el) && supply>0) N[1,bigc] = N[1,bigc] - rbinom(length(bigc),grew[bigc],1-1/(1+supply/el$K))
    if(isTRUE(sc$harvest) && sc$harvest_amt>0 && !(sum(N[1,harv])<sc$harvest_pause_below)){
      if(sc$harvest_amt>sum(N[1,harv])) N[1,harv] = floor(N[1,harv]*0.05) else {
        pool = rep(seq_along(harv),N[1,harv])
        N[1,harv] = N[1,harv] - tabulate(pool[sample.int(length(pool),sc$harvest_amt)],nbins=length(harv)) }
    }
    N
  }
  function(N0){
    N = matrix(0,nr+1,C,dimnames=list(pops,cls)); N[1,Lk] = N0[,1]; N[-1,2*nf+1:(2*nf)] = t(N0[,-1])
    k = MPM::project_from_rates(N,rates,years=nrow(covseries),after=after,keep="all")$kept
    o = array(0,c(dim(k)[3],2*nf,nr+1)); o[,,1] = t(k[1,Lk,])
    for(t in 1:nr) o[,,t+1] = t(k[t+1,2*nf+1:(2*nf),])
    o
  }
}
N0 = simA(0)[1,,]                   # starting numbers, as the simulator sets them
native = mpm_model(s,covseries,yearindex)
tA3 = system.time(A3 <- run(simA,R,20000))
tC = system.time(Cc <- run(function(i) native(N0),R,30000))
A4 = run(simA,R,40000)
cat("\nFixed water years. Seconds per run: simulator ",round(tA3[3]/R,3),"; rebuilt with MPM ",round(tC[3]/R,3),"\n",sep="")
compare(A3,A4,"Simulator against itself, other seeds")
compare(A3,Cc,"A against C: simulator, and the model rebuilt with MPM")
