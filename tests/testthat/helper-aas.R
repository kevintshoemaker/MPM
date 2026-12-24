# Old iterative AAS solver ---------------------------------
# the fixed-point loop do_aas() used before the exact solution, with an iteration cap; for tests only

do_aas_iter <- function(fys,js,as,f,t,tol=1e-6,maxit=1000){
  ss = c(js[[1]],as$mean)
  n=length(ss); m0 <- matrix(0,n,n) ; m0[n,n] <- ss[n] ;  m0[1,n] <- f*fys
  dif=Inf ; i=0
  while(dif>tol && i<maxit){
    l = popbio::lambda(m0)
    for(g in 1:(n-1)) m0[g:(g+1),g] = thistrans_aas(ss[g],l,t[[1]][g])
    dif = abs(popbio::lambda(m0) - l)
    i = i+1
  }
  if(dif>tol) warning("do_aas_iter() did not converge in ", maxit, " iterations")
  m0
}

# Tortoise model's vectorised AAS ---------------------------------
# do_aas_exact_vec() from the gopher tortoise range-wide PVA (K. Loope, 2026-11-17), copied unchanged; for tests only

do_aas_exact_vec <- function(js,as,f,t,tol=1e-12,maxit=100){
  n <- max(length(js),length(as),length(f),length(t))
  js <- rep_len(js,n); as <- rep_len(as,n); f <- rep_len(f,n); t <- rep_len(t,n)
  rhs <- f*js^t
  if(any(!is.finite(rhs)) || any(!is.finite(as)) || any(rhs < 0) || any(as < 0))
    stop("do_aas_exact_vec: inputs must be finite and non-negative (",sum(!is.finite(rhs) | !is.finite(as))," cells not finite)")
  lam <- as + rhs^(1/(t+1))     # at or above the root, so Newton descends onto it
  pos <- lam > 0
  step <- numeric(n)
  for(i in 1:maxit){
    step[pos] <- ((lam^t*(lam-as) - rhs) / ((t+1)*lam^t - as*t*lam^(t-1)))[pos]
    lam <- lam - step
    if(max(abs(step)) < tol) break
  }
  if(any(!is.finite(lam)) || max(abs(step)) > 1e-8)
    stop("do_aas_exact_vec: lambda did not converge in ",sum(!is.finite(lam) | abs(step) > 1e-8)," cells")
  sl <- js/lam
  # gam = fraction of juvenile survivors that mature; 1/t is the limit at sl == 1
  gam <- ifelse(sl==1, 1/t, (sl^(t-1)*(1-sl)) / (1-sl^t))
  data.frame(stay=js*(1-gam), mature=js*gam, fec=f, adsurv=as, lambda=lam)
}

# Tortoise model's yearly draw ---------------------------------
# do.stoch.proj() from the gopher tortoise range-wide PVA (2026-11-18 version), copied unchanged; for tests only

do.stoch.proj <- function(juv,ad,rates,ceil=Inf){
  juv <- floor(juv); ad <- floor(ad)
  n <- length(juv)
  ceil <- rep_len(ceil,n); ceil[is.na(ceil)] <- 0

  ad_surv <- rbinom(n,ad,rates$adsurv)
  stay <- rbinom(n,juv,rates$stay)
  p_mature <- ifelse(rates$stay < 1, pmin(1,rates$mature/(1-rates$stay)), 0)   # among those that did not stay
  mature <- rbinom(n,juv-stay,p_mature)

  room <- pmax(0,floor(ceil-ad_surv))
  matured <- pmin(mature,room)
  blocked <- mature-matured       # would have matured; no room, so they remain juveniles

  cbind(rpois(n,ad*rates$fec) + stay + blocked,
        ad_surv + matured)
}
