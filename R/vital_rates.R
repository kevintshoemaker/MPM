# Input helpers ---------------------------------

#' Table of vital rates, from values or from functions of covariates
#'
#' Builds the data frame that [rates_aas()] and [rates_unroll()] take: one row
#' per rate set, with the columns named as they expect. Each vital rate is
#' given as numbers, or as a formula or function of covariates such as
#' temperature, rainfall or density.
#'
#' @details
#' A vital rate can be:
#'
#' * a number, or a vector with one value per rate set;
#' * a one-sided formula, such as `~ plogis(b0 + b1 * temp)`, evaluated in
#'   `data`. Names that are not columns of `data` (here `b0` and `b1`) are
#'   looked up where the formula was written;
#' * a function of `data` that returns one value per row, or a single value.
#'
#' If any rate is a formula or a function and `data` is left out, the result
#' is a function of `data`: a model of the vital rates that can be called
#' each year with that year's covariates. Building one such model per
#' replicate, inside a function that holds the replicate's parameter draws,
#' carries parameter uncertainty through a simulation.
#'
#' `vital_rates()` evaluates what it is given and checks the result with
#' [check_vital_rates()]. It does not fit models or apply link functions:
#' write `plogis()`, `exp()` and limits such as `pmin()` in the formula.
#'
#' With one juvenile stage, `js` and `dur` are single rates. With several,
#' give a list with one element per stage, or a matrix with one column per
#' stage. A plain vector is always one stage, with one value per rate set.
#'
#' @param fys First-year survival.
#' @param js Juvenile survival; a list or matrix for several stages.
#' @param as Adult survival.
#' @param f Fecundity: female offspring per adult female per year, before
#'   first-year survival.
#' @param dur Duration of the juvenile stage in years; a list or matrix for
#'   several stages.
#' @param ... Further columns, by name: `js1_min` (start of a survival ramp),
#'   `dur1_min`, `dur1_max`, `dur1_sd` (variable durations), `old_age`,
#'   `max_age` (senescence). See [rates_unroll()].
#' @param data Optional data frame of covariates, one row per rate set.
#'
#' @return A data frame with columns `fys`, `js1`, ..., `as`, `f`, `dur1`,
#'   ... and one row per rate set; or, if rates depend on covariates and
#'   `data` is not given, a function of `data` that returns such a data frame.
#'
#' @seealso [check_vital_rates()], [rates_aas()], [rates_unroll()]
#'
#' @examples
#' # Plain values: three populations
#' vital_rates(fys = 0.45, js = c(0.70, 0.75, 0.80), as = 0.96, f = 1.5,
#'             dur = c(10, 9, 8))
#'
#' # Two juvenile stages
#' vital_rates(fys = 0.45, js = list(0.6, 0.8), as = 0.96, f = 1.5,
#'             dur = list(3, 6))
#'
#' # Rates that depend on temperature: warmer sites mature earlier and breed
#' # less often
#' b0 <- 2; b1 <- -0.4
#' model <- vital_rates(fys = 0.45, js = 0.75, as = 0.96,
#'                      f = ~ 2 * plogis(b0 + b1 * (temp - 20)),
#'                      dur = ~ pmax(6, pmin(12, round(24 - 0.7 * temp))))
#' sites <- data.frame(temp = c(18, 21, 24))
#' x <- model(sites)
#' x
#' lambda_from_rates(rates_unroll(x))
#'
#' @export
vital_rates <- function(fys,js,as,f,dur,...,data=NULL){
  stages = function(x,p){
    if(is.matrix(x)) x = lapply(seq_len(ncol(x)),function(j) x[,j])
    if(!is.list(x)) x = list(x)
    names(x) = paste0(p,seq_along(x))
    x
  }
  spec = c(if(!missing(fys)) list(fys=fys), if(!missing(js)) stages(js,"js"),
           if(!missing(as)) list(as=as), if(!missing(f)) list(f=f),
           if(!missing(dur)) stages(dur,"dur"), list(...))
  nm = names(spec)
  if(is.null(nm) || any(nm=="") || anyDuplicated(nm)) stop("every vital rate needs a name, used once")
  if(!is.null(data) && !is.data.frame(data)) stop("'data' must be a data frame of covariates")
  lazy = vapply(spec,function(s) is.function(s) || inherits(s,"formula"),TRUE)
  ok = lazy | vapply(spec,function(s) is.numeric(s) || (is.logical(s) && all(is.na(s))),TRUE)
  if(any(!ok)) stop("'",nm[!ok][1],"' must be numbers, a formula or a function")
  build = function(data){
    v = lapply(nm,function(k){
      s = spec[[k]]
      r = if(is.function(s)) s(data) else if(inherits(s,"formula")){
        if(length(s)!=2) stop("'",k,"': the formula must be one-sided, as in ~ a + b * x")
        eval(s[[2]],data,environment(s))
      } else s
      if(!is.numeric(r) && !(is.logical(r) && all(is.na(r)))) stop("'",k,"' did not give numbers")
      as.numeric(r)
    })
    len = lengths(v); n = max(len,nrow(data))
    bad = !len%in%c(1,n)
    if(any(bad)) stop("'",nm[bad][1],"' gives ",len[bad][1]," values for ",n," rate sets")
    x = as.data.frame(lapply(v,rep_len,n),col.names=nm)
    check_vital_rates(x)
    x
  }
  if(!any(lazy) || !is.null(data)) return(build(data))
  structure(function(data){
    if(!is.data.frame(data)) stop("'data' must be a data frame of covariates")
    build(data)
  },class=c("mpm_vital_model","function"),rates=spec)
}

#' @export
print.mpm_vital_model <- function(x,...){
  cat("Model of vital rates: call it with a data frame of covariates\n")
  s = attr(x,"rates")
  for(k in names(s)){
    d = if(is.function(s[[k]])) "a function" else if(inherits(s[[k]],"formula")) paste(deparse(s[[k]]),collapse=" ") else
      if(length(s[[k]])==1) format(s[[k]]) else paste(length(s[[k]]),"values")
    cat("  ",format(k,width=max(nchar(names(s)))),"  ",d,"\n",sep="")
  }
  invisible(x)
}

#' Check a table of vital rates
#'
#' Checks a data frame of vital rates before it goes to [rates_aas()] or
#' [rates_unroll()], and stops with a message naming the first row and column
#' at fault. The builders run the same checks themselves; this function lets
#' a table be checked when it is made.
#'
#' @details
#' Required columns are `fys`, `js1`, `js2`, ..., `as`, `f` and `dur1`,
#' `dur2`, ..., with no missing values: survival between 0 and 1, fecundity
#' not negative, durations above 0. Optional columns are checked if present:
#' `js1_min`, ... between 0 and 1; `dur1_min` and `dur1_max`, ... on either
#' side of the mean duration; `dur1_sd`, ... not negative; `old_age` and
#' `max_age` whole numbers, given together, with the maximum age above the
#' total juvenile duration. Other columns are left alone.
#'
#' @param x Data frame with one row per rate set.
#'
#' @return `x`, invisibly.
#'
#' @seealso [vital_rates()]
#'
#' @examples
#' x <- data.frame(fys = 0.45, js1 = c(0.70, 0.75), as = 0.96, f = 1.5,
#'                 dur1 = c(10, 9))
#' check_vital_rates(x)
#'
#' x$js1[2] <- 1.2
#' try(check_vital_rates(x))
#'
#' @export
check_vital_rates <- function(x){
  rate_options(x,rate_input(x,"x"))
  invisible(x)
}

#' Destination probabilities from logits, with a named reference
#'
#' Turns logits into the probabilities that a survivor moves to each of its
#' possible destination classes, for the `prob` element of a [rate_table()].
#' One destination is the reference, with a logit fixed at 0; the logits
#' given are for the other destinations, relative to it.
#'
#' @details
#' With logits `eta_j` for the destinations other than the reference,
#' `p_j = exp(eta_j) / (1 + sum(exp(eta)))` and the reference has
#' `p = 1 / (1 + sum(exp(eta)))`. With two destinations this is `plogis()`.
#'
#' The reference must be chosen. If every destination is given its own logit
#' and the same effect is added to all of them, the effect cancels and the
#' probabilities do not change, which is an easy mistake to make when a
#' model of several outcomes is written out by hand. Fixing one destination
#' at 0 makes each logit a statement about that destination against the
#' reference.
#'
#' @param eta Logits of the destinations other than the reference: a matrix
#'   with one row per rate set and one column per destination, or a vector
#'   with one value per rate set when there are two destinations in all.
#' @param ref Position of the reference among the destinations, counting the
#'   reference itself: 1 puts it first. It may be named, as in
#'   `c(stay = 1)`, to label its column.
#'
#' @return A matrix of probabilities with one row per rate set and one column
#'   per destination, the reference in position `ref`. Rows sum to 1.
#'
#' @seealso [rate_table()]
#'
#' @examples
#' # Stay or grow, by temperature: staying is the reference
#' temp <- c(-1, 0, 1)
#' prob_from_logits(-0.5 + 0.8 * temp, ref = c(stay = 1))
#'
#' # Three destinations: stay (reference), grow one class, grow two
#' eta <- cbind(grow1 = -0.5 + 0.8 * temp, grow2 = -2 + 1.2 * temp)
#' prob_from_logits(eta, ref = c(stay = 1))
#'
#' @export
prob_from_logits <- function(eta,ref){
  if(missing(ref)) stop("choose the reference destination with 'ref' (its logit is fixed at 0)")
  if(!is.matrix(eta)) eta = matrix(eta,ncol=1)
  if(!is.numeric(eta) || anyNA(eta)) stop("'eta' must be numeric with no missing values")
  D = ncol(eta)+1
  if(!is.numeric(ref) || length(ref)!=1 || is.na(ref) || ref%%1!=0 || ref<1 || ref>D) stop("'ref' must be a whole number between 1 and ",D)
  m = pmax(0,do.call(pmax,as.data.frame(eta)))    # largest logit of each row, the reference included
  e = exp(eta-m); e0 = exp(-m)
  tot = e0 + rowSums(e)
  p = cbind(e,e0)/tot
  ord = append(seq_len(D-1),D,after=ref-1)
  p = p[,ord,drop=FALSE]
  other = if(is.null(colnames(eta))) paste0("d",seq_len(D)[-ref]) else colnames(eta)
  colnames(p) = append(other,if(is.null(names(ref))) "ref" else names(ref),after=ref-1)
  p
}
