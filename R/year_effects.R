# Good and bad years ---------------------------------

#' Matrix square root of a correlation matrix
#'
#' Internal helper. Returns `L` with `L %*% t(L)` equal to `m`, for a matrix
#' that may be singular (a correlation of 1).
#'
#' @param m A correlation matrix.
#' @param what Name of the argument, for messages.
#'
#' @return A square matrix.
#'
#' @keywords internal
cor_root <- function(m,what){
  if(!is.matrix(m) || nrow(m)!=ncol(m) || anyNA(m) || any(abs(diag(m)-1)>1e-8) || any(abs(m-t(m))>1e-8) || any(abs(m)>1+1e-8))
    stop("'",what,"' must be a correlation matrix: symmetric, 1 on the diagonal")
  e = eigen(m,symmetric=TRUE)
  if(any(e$values< -1e-8)) stop("'",what,"' is not a possible correlation matrix (it has a negative eigenvalue)")
  e$vectors %*% (sqrt(pmax(e$values,0))*t(e$vectors))
}

#' Draw good and bad years
#'
#' Draws the random part of year-to-year variation before a projection: one
#' standard normal value for every year, population and named effect, with
#' the correlations asked for. The values are turned into vital rates by
#' [vary_beta()], [vary_lnorm()], [vary_gamma()] or [vary_from()] inside a
#' [vital_rates()] model, or used directly in a formula on the logit or log
#' scale.
#'
#' @details
#' An **effect** is a named source of variation that one or more vital rates
#' follow. Juvenile and adult survival that rise and fall together use the
#' same effect; fecundity may use another, correlated with the first through
#' `cor`.
#'
#' Every value has mean 0 and standard deviation 1. The three kinds of
#' correlation multiply: two values are correlated by their effects (`cor`),
#' by their populations (`pop_cor`) and by the years between them (`ar`).
#'
#' * `cor` is one number for every pair of effects, or a correlation matrix
#'   with one row per effect.
#' * `pop_cor` is one number, the correlation between any two populations of
#'   a group: 0 for populations with unrelated years, 1 for populations that
#'   share the same years, in between for a regional part and a local part.
#'   One number per effect gives each effect its own, such as a regional
#'   catastrophe beside partly local years. It may instead be a correlation
#'   matrix with one row per population, used for every effect.
#' * `groups` says which rows belong together when the rows of a projection
#'   are replicates, or several populations in each of several replicates.
#'   Rows of different groups are independent. Without it all rows are one
#'   group.
#' * `ar` is the correlation between one year and the next (a first-order
#'   autoregression), one number or one per effect. With different values
#'   for two effects, `cor` is the correlation of each year's new part, and
#'   the effects themselves are a little less correlated.
#'
#' **Catastrophes** are effects too: [vary_event()] is `TRUE` in the worst
#' years of an effect, as often as asked.
#'
#' `fixed` holds values that do not change between years, such as the
#' parameter values of each replicate from [draw_effects()]. Its columns are
#' added to every year's data frame.
#'
#' Draws use R's random number generator; call `set.seed()` first for a
#' repeatable result. Drawing the years once and reusing them gives every
#' scenario the same good and bad years.
#'
#' @param years Number of years.
#' @param pops Number of populations (rows of the projection), or their
#'   names.
#' @param effects Names of the effects.
#' @param cor Correlation among effects: one number or a matrix.
#' @param pop_cor Correlation among populations: one number, one per effect,
#'   or a matrix.
#' @param ar Correlation between successive years: one number, or one per
#'   effect.
#' @param groups Optional vector with one value per population.
#' @param fixed Optional data frame with one row per population, added
#'   unchanged to every year.
#'
#' @return A list of class `"mpm_year_effects"` with one data frame per
#'   year: one row per population and one column per effect, followed by the
#'   columns of `fixed`. `z[[year]]` is the `data` for a [vital_rates()]
#'   model.
#'
#' @seealso [vary_beta()], [draw_effects()], [vital_rates()],
#'   [project_from_rates()]
#'
#' @examples
#' # 50 years for 200 replicates of one population; survival and breeding
#' # tend to be good in the same years
#' set.seed(1)
#' z <- year_effects(50, pops = 200, effects = c("surv", "repro"), cor = 0.6)
#' z
#' head(z[[1]], 3)
#'
#' model <- vital_rates(fys = 0.45, js = ~ vary_beta(surv, 0.75, 0.08),
#'                      as = ~ vary_beta(surv, 0.96, 0.02),
#'                      f = ~ vary_lnorm(repro, 1.5, 0.5), dur = 9)
#' head(model(z[[1]]), 3)
#' N0 <- cbind(juv1 = rep(8, 200), adult = rep(4, 200))
#' out <- project_from_rates(N0, function(year, N) rates_aas(model(z[[year]])),
#'                      years = 50)
#' out
#'
#' # three populations in each of 100 replicates, sharing half their variation
#' z3 <- year_effects(20, pops = 300, effects = "year", pop_cor = 0.5,
#'                    groups = rep(1:100, each = 3))
#'
#' # a fire in 1 year in 20 that strikes all three populations at once, with
#' # otherwise unrelated years
#' zf <- year_effects(20, pops = 300, effects = c("year", "fire"),
#'                    pop_cor = c(0, 1), groups = rep(1:100, each = 3))
#' burnt <- vary_event(zf[[1]]$fire, 0.05)
#' table(rowSums(matrix(burnt, ncol = 3, byrow = TRUE)))   # none or all three
#'
#' @export
year_effects <- function(years,pops=1,effects="year",cor=0,pop_cor=0,ar=0,groups=NULL,fixed=NULL){
  if(!is.numeric(years) || length(years)!=1 || is.na(years) || years<1 || years!=floor(years)) stop("'years' must be a whole number of at least 1")
  pn = NULL
  if(is.character(pops)){ pn = pops; P = length(pops) } else {
    if(!is.numeric(pops) || length(pops)!=1 || is.na(pops) || pops<1 || pops!=floor(pops)) stop("'pops' must be a number of populations, or their names")
    P = pops
  }
  if(!is.character(effects) || !length(effects) || anyNA(effects) || anyDuplicated(effects) || any(effects!=make.names(effects)))
    stop("'effects' must be distinct names that can be used in a formula")
  E = length(effects)
  if(!is.numeric(cor) || !is.numeric(pop_cor) || !is.numeric(ar)) stop("'cor', 'pop_cor' and 'ar' must be numeric")
  if(!is.matrix(cor)){
    if(length(cor)!=1 || is.na(cor)) stop("'cor' must be one number or a matrix with one row per effect")
    cor = matrix(cor,E,E); diag(cor) = 1
  }
  if(nrow(cor)!=E) stop("'cor' needs one row per effect (",E,")")
  Le = cor_root(cor,"cor")
  if(!length(ar)%in%c(1,E) || anyNA(ar) || any(abs(ar)>=1)) stop("'ar' must be one number or one per effect, between -1 and 1")
  ar = rep(ar,length.out=E)
  Lp = NULL
  if(is.matrix(pop_cor)){
    if(!is.null(groups)) stop("give 'groups' or a matrix for 'pop_cor', not both")
    if(nrow(pop_cor)!=P) stop("'pop_cor' needs one row per population (",P,")")
    Lp = cor_root(pop_cor,"pop_cor")
  } else {
    if(!length(pop_cor)%in%c(1,E) || anyNA(pop_cor) || any(pop_cor<0 | pop_cor>1))
      stop("'pop_cor' must be one number between 0 and 1, one per effect, or a matrix with one row per population")
    if(!is.null(names(pop_cor)) && length(pop_cor)==E){
      if(!setequal(names(pop_cor),effects)) stop("the names of 'pop_cor' must be those of the effects")
      pop_cor = pop_cor[effects]
    }
    pop_cor = rep(unname(pop_cor),length.out=E)
    if(is.null(groups)) groups = rep(1L,P)
    if(length(groups)!=P || anyNA(groups)) stop("'groups' needs one value per population (",P,")")
    g = match(groups,unique(groups)); G = max(g)
  }
  if(!is.null(fixed)){
    if(!is.data.frame(fixed) || nrow(fixed)!=P) stop("'fixed' must be a data frame with one row per population (",P,")")
    if(any(names(fixed)%in%effects)) stop("'fixed' has a column named like an effect: ",paste(intersect(names(fixed),effects),collapse=", "))
  }
  # the year's new part: populations x effects
  new_part = function(){
    w = matrix(stats::rnorm(P*E),P,E)
    if(!is.null(Lp)) w = Lp %*% w else if(any(pop_cor>0))
      w = sweep(matrix(stats::rnorm(G*E),G,E)[g,,drop=FALSE],2,sqrt(pop_cor),"*") + sweep(w,2,sqrt(1-pop_cor),"*")
    w %*% t(Le)
  }
  out = vector("list",years); z = NULL
  for(t in seq_len(years)){
    # z_t = ar z_(t-1) + sqrt(1 - ar^2) e_t
    z = if(t==1) new_part() else sweep(z,2,ar,"*") + sweep(new_part(),2,sqrt(1-ar^2),"*")
    d = as.data.frame(z); names(d) = effects
    if(!is.null(fixed)) d = cbind(d,fixed)
    if(!is.null(pn)) rownames(d) = pn
    out[[t]] = d
  }
  structure(out,class="mpm_year_effects")
}

#' @export
print.mpm_year_effects <- function(x,...){
  y = unclass(x)
  cat("Year effects: ",length(y)," year(s), ",nrow(y[[1]])," population(s)\n",sep="")
  cat("  columns: ",paste(names(y[[1]]),collapse=", "),"\n",sep="")
  invisible(x)
}

# Vital rates from year effects ---------------------------------

#' Check the inputs of the mapping functions
#'
#' Internal helper for [vary_beta()] and its relatives.
#'
#' @param z,mean,sd As in [vary_beta()].
#'
#' @return `NULL`, invisibly.
#'
#' @keywords internal
vary_check <- function(z,mean,sd){
  if(!is.numeric(z) || anyNA(z)) stop("'z' must be numeric with no missing values")
  if(!is.numeric(mean) || !is.numeric(sd) || anyNA(mean) || anyNA(sd)) stop("'mean' and 'sd' must be numeric with no missing values")
  if(any(sd<0)) stop("'sd' must not be negative")
  if(!length(mean)%in%c(1,length(z)) || !length(sd)%in%c(1,length(z))) stop("'mean' and 'sd' need one value, or one per value of 'z'")
  invisible(NULL)
}

#' Vital rates that vary between years
#'
#' Turn the standard normal values from [year_effects()] into vital rates
#' with a chosen mean and standard deviation between years. A value of 0
#' gives the median year, positive values better years. Use them in the
#' formulas of a [vital_rates()] model.
#'
#' @details
#' Each value of `z` is placed at the same point of the chosen distribution
#' as it holds in the standard normal (quantile mapping): `vary_beta()` uses
#' a beta distribution, for survival and other probabilities;
#' `vary_lnorm()` a log-normal and `vary_gamma()` a gamma distribution, for
#' fecundity and other rates above zero. The mean and standard deviation are
#' those of the rate itself, so the mean is not shifted by the variation.
#'
#' The standard deviation is that between years, with sampling error in the
#' yearly estimates taken out; raw yearly estimates vary more than the rates
#' themselves.
#'
#' A probability with mean `m` cannot have a standard deviation of
#' `sqrt(m * (1 - m))` or more. `vary_beta()` stops if asked for one.
#'
#' `vary_from()` uses a set of values in place of a distribution, such as
#' the yearly estimates of a rate or the year effects of a fitted model.
#' Each year takes one of the values, all equally often on average, and
#' rates driven by correlated effects stay correlated. With `smooth = TRUE`
#' values between the given ones are also used.
#'
#' `vary_unif()` spreads the values evenly between `min` and `max`, for a
#' sensitivity analysis over a range.
#'
#' `vary_event()` is for catastrophes and other events that happen or do
#' not: it is `TRUE` in the share `prob` of years, those with the lowest
#' values of `z`. Because the event is an effect, it can be made more likely
#' in poor years (`cor` in [year_effects()]) and local or regional
#' (`pop_cor`). What the event does is written in the formula, such as
#' `~ 0.96 * ifelse(vary_event(fire, 0.05), 0.5, 1)`.
#'
#' Rates that follow the same effect move together exactly. For rates that
#' only tend to move together, give them different effects and a
#' correlation in [year_effects()].
#'
#' @param z Standard normal values: a column of a year's data frame from
#'   [year_effects()].
#' @param mean Mean of the rate over years: one value, or one per value of
#'   `z`.
#' @param sd Standard deviation of the rate between years, in the same form.
#' @param values Numeric vector of values to draw from.
#' @param smooth Logical. If `TRUE`, interpolate between the sorted values.
#' @param min,max Ends of the range: one value each, or one per value of `z`.
#' @param prob Probability of the event in a year: one value, or one per
#'   value of `z`.
#'
#' @return A numeric vector as long as `z`; for `vary_event()` a logical
#'   vector.
#'
#' @seealso [year_effects()], [draw_effects()], [vital_rates()]
#'
#' @examples
#' z <- c(-2, -1, 0, 1, 2)
#' vary_beta(z, mean = 0.75, sd = 0.08)
#' vary_lnorm(z, mean = 1.5, sd = 0.5)
#' vary_gamma(z, mean = 1.5, sd = 0.5)
#' vary_from(z, values = c(0.61, 0.70, 0.74, 0.79, 0.83))
#' vary_unif(z, min = 0.90, max = 0.98)
#' vary_event(z, prob = 0.05)
#'
#' # the mean and spread are those asked for
#' set.seed(1)
#' s <- vary_beta(rnorm(1e5), 0.96, 0.02)
#' c(mean(s), sd(s))
#'
#' @export
vary_beta <- function(z,mean,sd){
  vary_check(z,mean,sd)
  if(any(mean<=0 | mean>=1)) stop("'mean' must be between 0 and 1")
  lim = sqrt(mean*(1-mean))
  if(any(sd>=lim)) stop("a probability with mean ",signif(mean[which(sd>=lim)[1]],4)," cannot have a standard deviation of ",
                        signif(lim[which(sd>=lim)[1]],4)," or more")
  # a = m k, b = (1-m) k, k = m (1-m) / sd^2 - 1
  k = mean*(1-mean)/sd^2 - 1
  out = suppressWarnings(stats::qbeta(stats::pnorm(z,log.p=TRUE),mean*k,(1-mean)*k,log.p=TRUE))
  fixed = rep(sd==0,length.out=length(z))
  out[fixed] = rep(mean,length.out=length(z))[fixed]
  out
}

#' @rdname vary_beta
#' @export
vary_lnorm <- function(z,mean,sd){
  vary_check(z,mean,sd)
  if(any(mean<=0)) stop("'mean' must be above 0")
  # sigma^2 = log(1 + sd^2 / m^2)
  s2 = log(1+sd^2/mean^2)
  exp(log(mean) - s2/2 + sqrt(s2)*z)
}

#' @rdname vary_beta
#' @export
vary_gamma <- function(z,mean,sd){
  vary_check(z,mean,sd)
  if(any(mean<=0)) stop("'mean' must be above 0")
  # shape = m^2 / sd^2, rate = m / sd^2
  out = suppressWarnings(stats::qgamma(stats::pnorm(z,log.p=TRUE),shape=mean^2/sd^2,rate=mean/sd^2,log.p=TRUE))
  fixed = rep(sd==0,length.out=length(z))
  out[fixed] = rep(mean,length.out=length(z))[fixed]
  out
}

#' @rdname vary_beta
#' @export
vary_from <- function(z,values,smooth=FALSE){
  if(!is.numeric(z) || anyNA(z)) stop("'z' must be numeric with no missing values")
  if(!is.numeric(values) || !length(values) || anyNA(values)) stop("'values' must be numeric with no missing values")
  unname(stats::quantile(values,stats::pnorm(z),type=if(isTRUE(smooth)) 7 else 1))
}

#' @rdname vary_beta
#' @export
vary_unif <- function(z,min,max){
  if(!is.numeric(z) || anyNA(z)) stop("'z' must be numeric with no missing values")
  if(!is.numeric(min) || !is.numeric(max) || anyNA(min) || anyNA(max) || any(max<min)) stop("'min' and 'max' must be numeric, with 'max' not below 'min'")
  if(!length(min)%in%c(1,length(z)) || !length(max)%in%c(1,length(z))) stop("'min' and 'max' need one value, or one per value of 'z'")
  min + (max-min)*stats::pnorm(z)
}

#' @rdname vary_beta
#' @export
vary_event <- function(z,prob){
  if(!is.numeric(z) || anyNA(z)) stop("'z' must be numeric with no missing values")
  if(!is.numeric(prob) || anyNA(prob) || any(prob<0 | prob>1) || !length(prob)%in%c(1,length(z))) stop("'prob' must be between 0 and 1: one value, or one per value of 'z'")
  stats::pnorm(z) < prob
}

# Parameter values by replicate ---------------------------------

#' Draw parameter values that stay fixed within a run
#'
#' Draws one set of values for each of many parameter sets, before a
#' projection, for uncertainty in the vital rates and for sensitivity
#' analysis. The values do not change between years; good and bad years come
#' from [year_effects()], whose `fixed` argument takes the result.
#'
#' @details
#' Without `draws`, every effect is a standard normal value, turned into a
#' parameter inside a [vital_rates()] model by the same functions as year
#' effects: `vary_beta(u, 0.96, 0.01)` for a survival estimated as 0.96 with
#' standard error 0.01, `vary_lnorm()` or `vary_gamma()` for a rate above
#' zero, `vary_unif(u, 0.90, 0.98)` for a range. The result can be the
#' `mean` of a rate that also varies between years.
#'
#' With `lhs = TRUE` the values form a Latin hypercube: each effect is cut
#' into `sets` slices of equal probability, every slice is used once, and
#' the slices of different effects are paired at random. After mapping,
#' each parameter is spread evenly over its distribution or range. A Latin
#' hypercube with correlated effects is not available.
#'
#' With `draws`, a data frame with one row per draw from a posterior or a
#' bootstrap, each parameter set is one whole row, so the parameters keep
#' their joint distribution. Rows are taken without repeats while there are
#' enough of them. The columns keep their names, and `effects`, `cor` and
#' `lhs` are not used.
#'
#' `each` repeats every parameter set over that many rows, in order: several
#' runs of each set, several populations in a run, or both. The column
#' `set` numbers the parameter sets, for summarising results by set.
#'
#' The spread between years given to the model should then be variation
#' among years only. If it also holds sampling error, that error is counted
#' twice.
#'
#' @param sets Number of parameter sets.
#' @param effects Names of the uncertain quantities.
#' @param cor Correlation among them: one number or a matrix.
#' @param each Number of rows of the projection that share a parameter set.
#' @param draws Optional data frame of draws to take whole rows from.
#' @param lhs Logical. If `TRUE`, a Latin hypercube.
#'
#' @return A data frame with `sets * each` rows: the column `set`, then one
#'   column per effect, or the columns of `draws`.
#'
#' @seealso [year_effects()], [vary_beta()]
#'
#' @examples
#' # 100 parameter sets on a Latin hypercube, 20 runs of each
#' set.seed(1)
#' u <- draw_effects(100, c("u_js", "u_as", "u_f"), each = 20, lhs = TRUE)
#' head(u, 3)
#' z <- year_effects(30, pops = nrow(u), effects = "year", fixed = u)
#'
#' model <- vital_rates(fys = 0.45,
#'   js = ~ vary_beta(year, vary_unif(u_js, 0.65, 0.85), 0.08),
#'   as = ~ vary_beta(year, vary_unif(u_as, 0.93, 0.98), 0.01),
#'   f = ~ vary_unif(u_f, 1, 2), dur = 9)
#' N0 <- cbind(juv1 = rep(8, nrow(u)), adult = rep(4, nrow(u)))
#' out <- project_from_rates(N0, function(year, N) rates_aas(model(z[[year]])),
#'                      years = 30)
#' gone <- tapply(rowSums(out$N) == 0, u$set, mean)   # by parameter set
#' summary(gone)
#'
#' # whole rows of posterior draws (made up here)
#' post <- data.frame(js = rbeta(500, 75, 25), as = rbeta(500, 96, 4))
#' head(draw_effects(200, draws = post), 3)
#'
#' @export
draw_effects <- function(sets,effects="u",cor=0,each=1,draws=NULL,lhs=FALSE){
  whole = function(v) is.numeric(v) && length(v)==1 && !is.na(v) && v>=1 && v==floor(v)
  if(!whole(sets)) stop("'sets' must be a whole number of at least 1")
  if(!whole(each)) stop("'each' must be a whole number of at least 1")
  if(!is.null(draws)){
    if(!is.data.frame(draws) || !nrow(draws) || !ncol(draws)) stop("'draws' must be a data frame with one row per draw")
    if("set"%in%names(draws)) stop("'draws' must not have a column called 'set'")
    if(isTRUE(lhs)) message("'lhs' is not used with 'draws'")
    more = sets>nrow(draws)
    if(more) message("more parameter sets than rows of 'draws' (",nrow(draws),"): rows are used more than once")
    u = draws[sample.int(nrow(draws),sets,replace=more),,drop=FALSE]
  } else {
    if(!is.character(effects) || !length(effects) || anyNA(effects) || anyDuplicated(effects) || any(effects!=make.names(effects)) || "set"%in%effects)
      stop("'effects' must be distinct names that can be used in a formula, none of them 'set'")
    E = length(effects)
    if(!is.numeric(cor)) stop("'cor' must be numeric")
    if(!is.matrix(cor)){
      if(length(cor)!=1 || is.na(cor)) stop("'cor' must be one number or a matrix with one row per effect")
      cor = matrix(cor,E,E); diag(cor) = 1
    }
    if(nrow(cor)!=E) stop("'cor' needs one row per effect (",E,")")
    Le = cor_root(cor,"cor")
    if(isTRUE(lhs)){
      if(any(cor[upper.tri(cor)]!=0)) stop("a Latin hypercube with correlated effects is not available: use 'cor = 0'")
      # one value in each of 'sets' slices of equal probability, in random order
      u = vapply(seq_len(E),function(e) stats::qnorm((sample.int(sets)-stats::runif(sets))/sets),numeric(sets))
      u = matrix(u,sets,E)
    } else u = matrix(stats::rnorm(sets*E),sets,E) %*% t(Le)
    u = as.data.frame(u); names(u) = effects
  }
  i = rep(seq_len(sets),each=each)
  out = cbind(set=i,u[i,,drop=FALSE])
  rownames(out) = NULL
  out
}
