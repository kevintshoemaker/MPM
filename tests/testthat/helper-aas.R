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
