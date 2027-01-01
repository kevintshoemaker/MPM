# Stochastic projection ---------------------------------

#' Draw counts where there is something to draw
#'
#' Internal helper. `rbinom()` on the entries with at least one trial.
#'
#' @param size Vector of numbers of trials.
#' @param prob Vector of probabilities, one per entry.
#'
#' @return Numeric vector of counts.
#'
#' @keywords internal
draw_binom <- function(size,prob){
  out = numeric(length(size))
  w = which(size>0)
  if(length(w)) out[w] = stats::rbinom(length(w),size[w],prob[w])
  out
}

#' Probability of one outcome among those not yet drawn
#'
#' Internal helper for drawing several outcomes one at a time: `p / left`,
#' kept between 0 and 1, and 0 where nothing is left.
#'
#' @param p Probability of the outcome.
#' @param left Probability not yet used by earlier outcomes.
#'
#' @return Numeric vector.
#'
#' @keywords internal
share_left <- function(p,left){
  q = p/left
  q[!is.finite(q) | q<0] = 0
  q[q>1] = 1
  q
}

#' Read a ceiling
#'
#' Internal helper. Checks the `cap` argument of [project_step()] against a
#' rate table and returns the ceiling of each population with, for a ceiling
#' on a class, the class and the classes whose survivors can enter it, and
#' for a ceiling on the total, the classes counted.
#'
#' @param cap List with `n` and one of `class`, `breeders = TRUE` or
#'   `total = TRUE`.
#' @param x A rate table.
#' @param P Number of populations.
#'
#' @return `NULL` if `cap` is `NULL`; otherwise a list with `breeders`, `n`,
#'   `class` and `from` (0 and none unless the ceiling is on a class) and,
#'   for a ceiling on the total, `total`, the classes counted.
#'
#' @keywords internal
read_cap <- function(cap,x,P){
  if(is.null(cap)) return(NULL)
  msg = "'cap' must be a list with its ceiling 'n' and one of: one 'class', 'breeders = TRUE', 'total = TRUE'"
  if(!is.list(cap)) stop(msg)
  brd = isTRUE(cap$breeders); tot = isTRUE(cap$total)
  if(!"n"%in%names(cap) || (brd && tot) || ((brd || tot) && !is.null(cap[["class"]])) || (!brd && !tot && length(cap[["class"]])!=1)) stop(msg)
  if(!tot && !is.null(cap$classes)) stop("'cap': 'classes' goes with 'total = TRUE'")
  if(!(is.numeric(cap$n) || all(is.na(cap$n))) || !length(cap$n)%in%c(1,P)) stop("'cap': 'n' needs one value, or one per population")
  n = rep_len(cap$n,P); n[is.na(n)] = 0
  if(brd) return(list(breeders=TRUE,n=floor(n)))
  if(tot){
    k = cap$classes
    k = if(is.null(k)) seq_len(ncol(x$surv)) else if(is.character(k)) match(k,x$classes$name) else k
    if(!length(k) || anyNA(k) || any(k<1 | k>ncol(x$surv)) || anyDuplicated(k)) stop("'cap': 'classes' must name classes of the rate table, each once")
    return(list(breeders=FALSE,n=floor(n),class=0L,from=integer(0),total=k))
  }
  j = if(is.character(cap[["class"]])) match(cap[["class"]],x$classes$name) else cap[["class"]]
  if(is.na(j) || j<1 || j>ncol(x$surv)) stop("'cap': no such class")
  from = setdiff(which(rowSums(x$to==j,na.rm=TRUE)>0),j)
  stuck = from[rowSums(x$to[from,,drop=FALSE]==from,na.rm=TRUE)==0]
  if(length(stuck)) stop("'cap': animals of class ",x$classes$name[stuck[1]]," cannot stay in their class, so they cannot be held back from class ",x$classes$name[j])
  list(breeders=FALSE,class=j,n=floor(n),from=from)
}

#' Project populations one year, with chance in who lives and breeds
#'
#' Takes the numbers in each class of many populations and a rate table, and
#' draws the numbers one year later. Counts stay whole: every animal lives or
#' dies, and moves to one class.
#' This is the single step that [project_from_rates()] repeats; call it
#' directly from a simulator that has its own loop over years.
#'
#' @details
#' The census is just before breeding. Within the year:
#'
#' 1. **Breeding.** The breeders of each class are a binomial draw on
#'    `frac_repro`. Births are a Poisson draw on breeders times `fec`. Births
#'    are shared among the newborn classes by `born_share`, and those that
#'    survive their first year are a binomial draw on `fys`.
#' 2. **Survival.** Each animal counted at the census has one fate: it dies,
#'    or arrives in one of the destination classes of its class. With
#'    `surv_repro` in the rate table, breeders and non-breeders survive at
#'    their own rates.
#' 3. **Ceiling** on a class or on breeders, if `cap` asks for one.
#' 4. Next year's numbers are the arrivals plus the first-year survivors.
#' 5. **Ceiling on the total**, if `cap` asks for one.
#'
#' With every animal breeding (`frac_repro = 1`), births followed by
#' first-year survival have the same distribution as one Poisson draw on
#' `fec * fys`.
#'
#' **Ceiling on a class.** `cap = list(class = , n = )` limits the number in
#' one class.
#' Animals already in the class are not affected. Survivors arriving from
#' other classes enter only while there is room under `n` after the class's
#' own survivors; the rest stay in the class they came from. Nobody dies of
#' crowding, and survival and breeding are unchanged. Where several classes
#' feed the capped class, room is shared among their arrivals at random. A
#' class whose animals cannot stay in it (an age class) cannot be held back,
#' so a cap that would need that is an error.
#'
#' **Ceiling on breeders.** `cap = list(breeders = TRUE, n = )` limits the
#' number that breed in a population, whatever their class, and works for
#' any model, including those with one class per year of age. The would-be
#' breeders of each class are drawn as usual; if there are more than `n`,
#' that many are chosen among them at random and the rest do not breed this
#' year. Nobody dies of crowding. What becomes of the animals held back
#' depends on the rate table. If survival does not depend on breeding they
#' survive like any other animal of their class. If the table has
#' `surv_repro` they survive at the rate of non-breeders, which for a table
#' from `rates_unroll(by_breeding = TRUE)` is juvenile survival. The breeders
#' are chosen afresh each year, so an animal that bred last year has no
#' prior claim.
#' The ceiling counts breeders of classes with fecundity above zero; classes
#' that breed without leaving young of their own in the table (males, in a
#' model of both sexes) are not limited by it.
#'
#' **Ceiling on the total.** `cap = list(total = TRUE, n = )` limits the
#' size of a population, and works for any model. Where next year's numbers
#' are above `n`, the animals over the ceiling are removed, chosen at random
#' with every animal equally likely, whatever its class and whether it was
#' born this year or earlier. They are returned as `removed`, apart from
#' `deaths`. `classes` in the list (names or numbers) counts and removes
#' among those classes only. This is the ceiling to use when nothing else in
#' the model limits growth.
#'
#' **Which rates apply to which population.** With one rate set per
#' population, in order, nothing more is needed. One rate set is used for
#' all populations. Otherwise `index` gives the rate set of each population;
#' it may be `NA` for a population with no animals.
#'
#' A warning is given when animals are in a class that has neither survival
#' nor breeding in their rate set, such as an age class beyond that
#' population's maximum age: they would vanish without effect.
#'
#' Draws use R's random number generator; call `set.seed()` first for a
#' repeatable result.
#'
#' @param N Numbers by class: a matrix with one row per population and one
#'   column per class, or a vector for one population. Whole numbers.
#' @param rates A rate table; see [rate_table()], [rates_aas()],
#'   [rates_unroll()].
#' @param index Optional integer vector: the rate set of each population.
#' @param cap Optional ceiling: a list with `n` (one value, or one per
#'   population; `NA` is taken as 0, `Inf` as no limit) and one of `class`
#'   (name or number of the class to limit), `breeders = TRUE` or
#'   `total = TRUE` (with, optionally, `classes`).
#'
#' @return A list with `N`, next year's numbers in the same shape as the
#'   input, and the events of the year: `breeders` and `deaths` (population
#'   by class), `births` (per population), `recruits` (population by newborn
#'   class) and `blocked` (per population: arrivals, or would-be breeders,
#'   held back by the ceiling). With a ceiling on breeders, `breeders` holds
#'   those that bred. If the rate table has `fys_steps`, `steps` holds the
#'   young alive after each step (population by step); otherwise it is
#'   `NULL`. `survivors` holds the survivors of each class by the destination
#'   drawn for them: an array of population by class by destination, laid
#'   out like `to` in the rate table, so `survivors[, c, d]` went from class
#'   `c` to class `to[c, d]`. With a ceiling on a class, `blocked` of them
#'   stayed in their class of origin instead. With a ceiling on the total,
#'   `removed` holds the animals taken out (population by class); otherwise
#'   it is `NULL`.
#'
#' @seealso [project_from_rates()], [move_year()], [rate_table()]
#'
#' @examples
#' # 1,000 populations with the same rates, 20 juveniles and 10 adults each
#' rt <- rates_aas(data.frame(fys = 0.45, js1 = 0.75, as = 0.96, f = 1.5,
#'                            dur1 = 9))
#' N <- cbind(juv1 = rep(20, 1000), adult = rep(10, 1000))
#' set.seed(1)
#' out <- project_step(N, rt)
#' colMeans(out$N)
#' drop(rate_matrix(rt) %*% c(20, 10))   # the expected numbers
#'
#' # no more than 12 adults in a population
#' capped <- project_step(N, rt, cap = list(class = "adult", n = 12))
#' max(capped$N[, "adult"])
#' mean(capped$blocked)
#'
#' # no more than 30 animals in a population
#' full <- project_step(N, rt, cap = list(total = TRUE, n = 30))
#' max(rowSums(full$N))
#' colMeans(full$removed)
#'
#' @export
project_step <- function(N,rates,index=NULL,cap=NULL){
  x = rates
  if(!inherits(x,"mpm_rates")) stop("'rates' must be a rate table")
  C = ncol(x$surv); n = nrow(x$surv); K = length(x$born_into)
  vec = !is.matrix(N)
  if(vec) N = matrix(N,1)
  if(!is.numeric(N) || ncol(N)!=C) stop("'N' needs one column per class (",C,")")
  if(anyNA(N) || any(N<0) || any(N!=floor(N))) stop("'N' must hold whole numbers that are not negative")
  P = nrow(N); nm = x$classes$name
  if(is.null(index)){
    if(!n%in%c(1,P)) stop("'rates' has ",n," rate sets for ",P," populations: give 'index'")
    idx = if(n==1) rep(1L,P) else NULL
  } else {
    idx = index
    if(length(idx)!=P || any(idx<1 | idx>n | idx!=floor(idx),na.rm=TRUE)) stop("'index' needs one rate set (1 to ",n,") per population")
    if(any(is.na(idx) & rowSums(N)>0)) stop("'index' is NA for a population that has animals (first is population ",which(is.na(idx) & rowSums(N)>0)[1],")")
    idx[is.na(idx)] = 1L
  }
  pick = function(m,c) if(is.null(idx)) m[,c] else m[idx,c]
  cp = read_cap(cap,x,P)
  storage.mode(N) = "double"

  # breeding: breeders, births, first-year survivors
  br = matrix(0,P,C); lam = blocked = numeric(P)
  bc = which(colSums(x$frac_repro*x$fec)>0)
  # with survival by breeding status, breeders are also drawn in classes that leave no young (males)
  for(c in if(is.null(x$surv_repro)) bc else which(colSums(x$frac_repro)>0)){
    fr = pick(x$frac_repro,c)
    br[,c] = if(all(fr==1)) N[,c] else draw_binom(N[,c],fr)
  }
  # ceiling on breeders: those that breed are chosen at random among the would-be breeders
  if(!is.null(cp) && cp$breeders){
    rest = rowSums(br); take = pmin(rest,cp$n); blocked = rest - take
    if(any(blocked>0)) for(c in bc){
      rest = rest - br[,c]
      a = if(c==bc[length(bc)]) take else stats::rhyper(P,br[,c],rest,take)
      take = take - a; br[,c] = a
    }
  }
  for(c in bc) lam = lam + br[,c]*pick(x$fec,c)
  births = numeric(P); w = which(lam>0)
  if(length(w)) births[w] = stats::rpois(length(w),lam[w])
  rec = matrix(0,P,K); left = births; pl = rep(1,P)
  # first-year survival in named steps: drawn in turn before the split among newborn classes
  st = x$fys_steps; steps = NULL
  if(!is.null(st)){
    steps = matrix(0,P,ncol(st),dimnames=list(rownames(N),colnames(st)))
    for(s in seq_len(ncol(st))) steps[,s] = left = draw_binom(left,pick(st,s))
  }
  for(k in seq_len(K)){
    sh = pick(x$born_share,k)
    b = if(k==K) left else draw_binom(left,if(k==1) sh else share_left(sh,pl))
    left = left - b; pl = pl - sh
    rec[,k] = if(is.null(st)) draw_binom(b,pick(x$fys,k)) else b
  }

  # survival and destinations: one fate per animal
  new = dead = matrix(0,P,C); held = NULL; lost = 0
  went = array(0,c(P,C,ncol(x$to)))
  for(c in which(colSums(N)>0)){
    s = if(is.null(x$surv_repro)) draw_binom(N[,c],pick(x$surv,c)) else
      draw_binom(br[,c],pick(x$surv_repro,c)) + draw_binom(N[,c]-br[,c],pick(x$surv,c))
    dead[,c] = N[,c] - s
    lost = lost + sum(N[pick(x$surv,c)==0 & pick(x$frac_repro,c)*pick(x$fec,c)==0,c])
    ds = which(!is.na(x$to[c,])); pl = rep(1,P)
    for(d in ds){
      p = if(is.null(idx)) x$prob[,c,d] else x$prob[idx,c,d]
      m = if(d==ds[length(ds)]) s else draw_binom(s,if(d==ds[1]) p else share_left(p,pl))
      s = s - m; pl = pl - p
      j = x$to[c,d]; went[,c,d] = m
      if(!is.null(cp) && !cp$breeders && j==cp$class && c!=j) held = cbind(held,m) else new[,j] = new[,j] + m
    }
  }

  if(lost>0) warning(lost," animal(s) are in a class with no survival and no breeding in their rate set; they leave no trace")

  # ceiling: arrivals enter while there is room; the rest stay where they were
  if(!is.null(cp) && !is.null(held)){
    from = cp$from[colSums(N[,cp$from,drop=FALSE])>0]
    room = pmax(0,cp$n-new[,cp$class])
    take = pmin(rowSums(held),room); rest = rowSums(held)
    for(i in seq_along(from)){
      e = held[,i]; rest = rest - e
      a = if(i==length(from)) take else stats::rhyper(P,e,rest,take)
      take = take - a
      new[,cp$class] = new[,cp$class] + a
      new[,from[i]] = new[,from[i]] + e - a
      blocked = blocked + e - a
    }
  }
  for(k in seq_len(K)) new[,x$born_into[k]] = new[,x$born_into[k]] + rec[,k]

  # ceiling on the total: animals over it are removed, every animal equally likely
  gone = NULL
  if(!is.null(cp$total)){
    gone = matrix(0,P,C); k = cp$total
    rest = rowSums(new[,k,drop=FALSE]); take = pmax(0,rest-cp$n)
    if(any(take>0)) for(c in k){
      rest = rest - new[,c]
      a = if(c==k[length(k)]) take else stats::rhyper(P,new[,c],rest,take)
      take = take - a; gone[,c] = a; new[,c] = new[,c] - a
    }
    dimnames(gone) = list(rownames(N),nm)
  }

  dimnames(new) = dimnames(br) = dimnames(dead) = list(rownames(N),nm)
  dimnames(went) = list(rownames(N),nm,NULL)
  colnames(rec) = nm[x$born_into]
  if(vec) new = new[1,]
  list(N=new,breeders=br,births=births,recruits=rec,deaths=dead,blocked=blocked,steps=steps,survivors=went,removed=gone)
}

#' Project populations over many years
#'
#' Repeats [project_step()], with rates that may change from year to year
#' and may depend on the numbers present.
#'
#' @details
#' `rates` can be:
#'
#' * a rate table, used every year;
#' * a list of rate tables, one per year;
#' * a function of the year (1, 2, ...) and the current numbers `N` that
#'   returns a rate table. This is where rates that depend on climate or on
#'   density come in: build the table from a [vital_rates()] model and that
#'   year's covariates. The function may instead return a list with
#'   elements `rates` and, optionally, `index` and `cap`, to change those by
#'   year as well, for example to build rate sets for occupied populations
#'   only.
#'
#' `after`, if given, is a function of the year and the numbers that returns
#' the numbers to carry forward. Use it for movement among populations (see
#' [move_year()]) and for steps that MPM does not do, such as harvest. If
#' the function takes a third argument it also receives the year's result
#' from [project_step()], so that, for example, the year's recruits can be
#' moved apart from older animals.
#'
#' Storing every population in every year can take a great deal of memory,
#' so by default only totals are kept. `keep = "sizes"` also stores the size
#' of every population in every year (all classes together), which is what
#' `summary()` needs for extinction risk; see
#' [summary.mpm_projection()]. `keep = "all"` returns the full record by
#' class. A function given as `keep` is called with the year (0 for the
#' start) and the numbers, and what it returns is stored.
#'
#' @param N Starting numbers: one row per population and one column per
#'   class, or a vector for one population.
#' @param rates A rate table, a list of them, or a function; see Details.
#' @param years Number of years to project.
#' @param index,cap As for [project_step()].
#' @param after Optional function of the year, the numbers and, if it takes
#'   a third argument, the year's result from [project_step()]; it returns
#'   numbers.
#' @param keep `"totals"` (the default), `"sizes"`, `"all"`, or a function
#'   of the year and the numbers.
#'
#' @return A list of class `"mpm_projection"` with `N`, the numbers at the
#'   end; `totals`, the number in each class summed over populations, one
#'   row per year from year 0; `events`, the breeders, births, recruits,
#'   deaths and blocked arrivals of each year, summed over populations
#'   (with `fys_steps` in the rate table, also the young alive after each
#'   step; with a ceiling on the total, also the animals `removed`); and
#'   `kept`: with `keep = "sizes"` a matrix of populations by years, with
#'   `keep = "all"` an array of populations by classes by years, with a
#'   function a list of its results.
#'
#' @seealso [project_step()], [summary.mpm_projection()], [vital_rates()]
#'
#' @examples
#' # 500 populations for 20 years at constant rates
#' rt <- rates_aas(data.frame(fys = 0.45, js1 = 0.75, as = 0.96, f = 1.5,
#'                            dur1 = 9))
#' N0 <- cbind(juv1 = rep(20, 500), adult = rep(10, 500))
#' set.seed(1)
#' out <- project_from_rates(N0, rt, years = 20)
#' out
#' tail(out$totals, 3)
#'
#' # fecundity falls as adults approach 30: rates rebuilt each year
#' model <- vital_rates(fys = 0.45, js = 0.75, as = 0.96,
#'                      f = ~ 1.5 * pmax(0, 1 - adults / 30), dur = 9)
#' dd <- function(year, N) rates_aas(model(data.frame(adults = N[, "adult"])))
#' out2 <- project_from_rates(N0, dd, years = 20,
#'                       keep = function(year, N) mean(rowSums(N) == 0))
#' unlist(out2$kept)   # share of populations extinct, by year
#'
#' @export
project_from_rates <- function(N,rates,years,index=NULL,cap=NULL,after=NULL,keep="totals"){
  vec = !is.matrix(N)
  if(vec) N = matrix(N,1)
  if(!is.numeric(years) || length(years)!=1 || years<1 || years!=floor(years)) stop("'years' must be a whole number of at least 1")
  fixed = inherits(rates,"mpm_rates")
  if(!fixed && !is.function(rates) && !(is.list(rates) && length(rates)>=years && all(vapply(rates,inherits,TRUE,"mpm_rates"))))
    stop("'rates' must be a rate table, a list with one rate table per year, or a function of the year and the numbers")
  if(!is.null(after) && !is.function(after)) stop("'after' must be a function of the year and the numbers")
  kf = is.function(keep)
  if(!kf && !(is.character(keep) && length(keep)==1 && keep%in%c("totals","sizes","all"))) stop("'keep' must be \"totals\", \"sizes\", \"all\" or a function")
  P = nrow(N); C = ncol(N)
  totals = matrix(0,years+1,C,dimnames=list(0:years,colnames(N)))
  events = matrix(0,years,5,dimnames=list(1:years,c("breeders","births","recruits","deaths","blocked")))
  kept = if(kf) vector("list",years+1) else if(keep=="all") array(0,c(P,C,years+1),list(rownames(N),colnames(N),0:years)) else
    if(keep=="sizes") matrix(0,P,years+1,dimnames=list(rownames(N),0:years)) else NULL
  store = function(t,N){
    totals[t+1,] <<- colSums(N)
    if(kf) kept[t+1] <<- list(keep(t,N)) else if(is.matrix(kept)) kept[,t+1] <<- rowSums(N) else if(!is.null(kept)) kept[,,t+1] <<- N
  }
  store(0,N)
  si = ri = NULL
  for(t in seq_len(years)){
    r = if(fixed) rates else if(is.function(rates)) rates(t,N) else rates[[t]]
    ix = index; cp = cap
    if(!inherits(r,"mpm_rates")){
      if(!is.list(r) || !inherits(r$rates,"mpm_rates")) stop("the 'rates' function must return a rate table, or a list with a rate table called 'rates' (year ",t,")")
      if(!is.null(r$index)) ix = r$index
      if(!is.null(r$cap)) cp = r$cap
      r = r$rates
    }
    y = project_step(N,r,ix,cp)
    N = y$N
    if(t==1 && is.null(colnames(totals))) colnames(totals) = colnames(N)
    if(t==1 && !is.null(y$steps)){
      events = cbind(events,matrix(0,years,ncol(y$steps),dimnames=list(NULL,colnames(y$steps))))
      si = 5+seq_len(ncol(y$steps))
    }
    events[t,1:5] = c(sum(y$breeders),sum(y$births),sum(y$recruits),sum(y$deaths),sum(y$blocked))
    if(!is.null(y$steps) && length(si)==ncol(y$steps)) events[t,si] = colSums(y$steps)
    if(!is.null(y$removed)){
      if(is.null(ri)){ events = cbind(events,removed=0); ri = ncol(events) }
      events[t,ri] = sum(y$removed)
    }
    if(!is.null(after)){
      N = if(length(formals(after))>2) after(t,N,y) else after(t,N)
      if(!is.matrix(N) || nrow(N)!=P || ncol(N)!=C || anyNA(N) || any(N<0) || any(N!=floor(N))) stop("'after' must return whole numbers for the same populations and classes (year ",t,")")
    }
    store(t,N)
  }
  if(vec) N = N[1,]
  structure(list(N=N,totals=totals,events=events,kept=kept),class="mpm_projection")
}

#' @export
print.mpm_projection <- function(x,...){
  yrs = nrow(x$totals)-1; tot = rowSums(x$totals)
  cat("Projection of ",if(is.matrix(x$N)) nrow(x$N) else 1," population(s) over ",yrs," year(s)\n",sep="")
  cat("  total at the start: ",format(tot[1],big.mark=","),"; at the end: ",format(tot[yrs+1],big.mark=","),"\n",sep="")
  if(is.matrix(x$N)) cat("  populations with no animals at the end: ",sum(rowSums(x$N)==0),"\n",sep="")
  invisible(x)
}

#' Extinction risk and population size from a projection
#'
#' Summarises the runs of [project_from_rates()]: for every year, the share of
#' runs at or below a threshold, the share that have been there at any time
#' so far, and the mean and spread of population size; and for every run,
#' the year it first reached the threshold.
#'
#' @details
#' The projection must have kept the size of every population in every
#' year: `keep = "sizes"`, or `keep = "all"`.
#'
#' A run is **at or below the threshold** in a year when its size is
#' `threshold` or less. With `threshold = 0` that is extinction; a higher
#' value gives the risk of falling to a size thought too small to recover
#' from (quasi-extinction). `below` is the share of runs there in the year,
#' and `ever` the share that have been there in that year or an earlier
#' one. The two differ when a population can recover, and for extinction
#' only when animals can arrive from elsewhere.
#'
#' By default every row of the projection is a run. `groups` gives the run
#' of each row when a run has several populations; their sizes are added,
#' so the threshold applies to the run as a whole. `by` labels the runs,
#' such as the column `set` from [draw_effects()], and gives one summary
#' per label: the table a sensitivity analysis starts from.
#'
#' @param object A projection from [project_from_rates()].
#' @param threshold Size at or below which a run counts; 0 for extinction.
#' @param by Optional labels, one per row of the projection (or one per
#'   run), for a separate summary of each.
#' @param groups Optional vector with one value per row of the projection:
#'   the run it belongs to.
#' @param classes Optional names or numbers of the classes to count, such as
#'   adults only. Needs `keep = "all"`.
#' @param probs Two probabilities for the lower and upper limits of size.
#' @param ... Not used.
#'
#' @return A list of class `"summary.mpm_projection"` with `by_year`, a data
#'   frame with one row per year (and per label of `by`): `year`, `runs`,
#'   `below`, `ever`, and `mean`, `lower`, `median`, `upper` of size;
#'   `final`, its rows for the last year; `time`, for each run the first
#'   year at or below the threshold (`NA` if never); and `threshold`.
#'
#' @seealso [project_from_rates()], [draw_effects()]
#'
#' @examples
#' rt <- rates_aas(data.frame(fys = 0.45, js1 = 0.75, as = 0.96, f = 1.5,
#'                            dur1 = 9))
#' N0 <- cbind(juv1 = rep(8, 500), adult = rep(4, 500))
#' set.seed(1)
#' out <- project_from_rates(N0, rt, years = 50, keep = "sizes")
#' s <- summary(out)
#' s
#' tail(s$by_year, 3)
#' plot(ever ~ year, s$by_year, type = "l", ylab = "Share of runs extinct")
#' summary(s$time)   # years to extinction, for the runs that died out
#'
#' # risk of falling to 5 animals or fewer
#' summary(out, threshold = 5)$final
#'
#' @export
summary.mpm_projection <- function(object,threshold=0,by=NULL,groups=NULL,classes=NULL,probs=c(0.05,0.95),...){
  k = object$kept
  if(is.matrix(k)){
    if(!is.null(classes)) stop("'classes' needs a projection run with keep = \"all\"")
    S = k
  } else if(is.array(k) && length(dim(k))==3){
    cl = if(is.null(classes)) seq_len(dim(k)[2]) else if(is.character(classes)) match(classes,dimnames(k)[[2]]) else classes
    if(!length(cl) || anyNA(cl) || any(cl<1 | cl>dim(k)[2])) stop("'classes' must name classes of the projection")
    S = apply(k[,cl,,drop=FALSE],c(1,3),sum)
  } else stop("the projection did not keep the size of every population: run project_from_rates() with keep = \"sizes\" or \"all\"")
  if(!is.numeric(threshold) || length(threshold)!=1 || is.na(threshold) || threshold<0) stop("'threshold' must be one number, 0 or more")
  if(!is.numeric(probs) || length(probs)!=2 || anyNA(probs) || any(probs<0 | probs>1) || probs[1]>probs[2]) stop("'probs' must be two probabilities, the lower first")
  P = nrow(S); g = NULL
  if(!is.null(groups)){
    if(length(groups)!=P || anyNA(groups)) stop("'groups' needs one value per row of the projection (",P,")")
    g = match(groups,unique(groups))
    S = rowsum(S,g,reorder=FALSE); rownames(S) = unique(groups)
  }
  R = nrow(S); b = NULL
  if(!is.null(by)){
    if(anyNA(by) || !length(by)%in%c(P,R)) stop("'by' needs one value per row of the projection (",P,")",if(R!=P) paste0(" or per run (",R,")"))
    if(length(by)!=R){
      if(any(by!=by[match(g,g)])) stop("'by' must be the same for all rows of a run")
      by = by[!duplicated(g)]
    }
    b = by
  }
  yrs = as.numeric(colnames(S)); Y = ncol(S)
  below = ever = S<=threshold
  for(t in seq_len(Y)[-1]) ever[,t] = ever[,t] | ever[,t-1]
  # first year at or below the threshold
  time = yrs[pmin(rowSums(!ever)+1,Y)]; time[!ever[,Y]] = NA
  names(time) = rownames(S)
  one = function(i){
    q = apply(S[i,,drop=FALSE],2,stats::quantile,probs=c(probs[1],0.5,probs[2]),names=FALSE)
    data.frame(year=yrs,runs=length(i),below=colMeans(below[i,,drop=FALSE]),ever=colMeans(ever[i,,drop=FALSE]),
               mean=colMeans(S[i,,drop=FALSE]),lower=q[1,],median=q[2,],upper=q[3,])
  }
  if(is.null(b)) tab = one(seq_len(R)) else {
    lv = unique(b)
    tab = do.call(rbind,lapply(lv,function(v) cbind(by=v,one(which(b==v)))))
  }
  rownames(tab) = NULL
  final = tab[tab$year==yrs[Y],,drop=FALSE]; rownames(final) = NULL
  structure(list(by_year=tab,final=final,time=time,threshold=threshold),class="summary.mpm_projection")
}

#' @export
print.summary.mpm_projection <- function(x,...){
  f = x$final; yr = f$year[1]
  what = if(x$threshold==0) "extinct" else paste0("at or below ",x$threshold)
  cat("Projection summary: ",length(x$time)," run(s) over ",yr," year(s)\n",sep="")
  if(nrow(f)==1){
    cat("  ",what," in year ",yr,": ",format(100*f$below,digits=3),"%; at any time: ",format(100*f$ever,digits=3),"%\n",sep="")
    cat("  size in year ",yr,": median ",format(f$median)," (",format(f$lower)," to ",format(f$upper),")\n",sep="")
  } else {
    cat("  ",nrow(f)," sets of runs ('by'); share ",what," at any time: ",format(100*min(f$ever),digits=3),"% to ",format(100*max(f$ever),digits=3),"%\n",sep="")
    cat("  see $final for the last year of each set and $by_year for all years\n")
  }
  invisible(x)
}
