# Rate tables ---------------------------------

#' Rate table: survival, transitions and reproduction for many rate sets
#'
#' A rate table describes `n` rate sets over `C` classes, keeping survival
#' and transitions apart from reproduction. A rate set can stand for a
#' population, a year, a replicate, or any combination of them. It holds any
#' stage-, size- or age-structured model, including those built by
#' [do_unroll()] and [do_aas()].
#'
#' @details
#' An animal in class `c` survives the year with probability `surv[, c]`. A
#' survivor moves to one of the destination classes `to[c, ]` with
#' probabilities `prob[, c, ]`, which sum to 1. A share `frac_repro[, c]` of
#' the class breeds, each breeder has `fec[, c]` offspring, a share
#' `born_share[, k]` of the offspring belongs to newborn class `born_into[k]`,
#' and those survive their first year with probability `fys[, k]`. The census
#' is just before breeding, so newborns are first counted at age 1.
#'
#' **Why the parts are kept apart.** A projection matrix adds survival,
#' transitions and reproduction together, and they cannot be recovered from
#' it. Simulating whole animals needs them separately: survival and
#' transitions are one fate per animal, births are counts, and a good or bad
#' year acts on survival and fecundity, not on matrix entries. Build a rate
#' table from vital rates where you can; [rates_from_matrix()] is for
#' matrices that are already split into the two parts.
#'
#' **Survival that depends on breeding.** With `surv_repro`, the breeders of
#' a class survive with that probability and the rest with `surv`. The
#' projection matrix uses the average of the two, weighted by `frac_repro`;
#' [project_year()] draws the breeders first and then each group's survivors.
#' Destinations are the same for both groups.
#'
#' Values are recycled over rate sets. A vector given for `surv`,
#' `frac_repro` or `fec` is one value per class; a matrix has one row per rate
#' set. A vector given for `fys` is one value per rate set, and a vector given
#' for `born_share` is one value per newborn class.
#'
#' @param surv Survival of each class: a vector (one rate set) or a matrix
#'   with one row per rate set and one column per class.
#' @param to Integer matrix with one row per class and one column per
#'   possible destination: the classes a survivor can be in next year. Unused
#'   entries are `NA`. A vector is taken as one destination per class.
#' @param prob Probability of each destination: an array with dimensions rate
#'   set, class, destination, or a class by destination matrix for one rate
#'   set. May be omitted when every class has a single destination.
#' @param frac_repro Share of each class that breeds.
#' @param fec Offspring per breeder, before first-year survival.
#' @param fys First-year survival: one value, one per rate set, or a matrix
#'   with one row per rate set and one column per newborn class.
#' @param born_into Integer vector. The classes that newborns enter.
#' @param born_share Share of the offspring in each newborn class: a vector
#'   (one value per newborn class) or a matrix with one row per rate set.
#' @param classes Class labels: a character vector of names, or a data frame
#'   with one row per class and a `name` column (and, for example, `age`,
#'   `stage`, `sex`).
#' @param lambda_ref Optional. The growth rate assumed when the transition
#'   probabilities were derived (AAS models), one value per rate set.
#' @param surv_repro Optional. Survival of the animals that breed in the
#'   year, in the same form as `surv`, which then applies to those that do
#'   not breed. Leave out when survival does not depend on breeding.
#' @param fys_steps Optional. First-year survival as a series of steps, for
#'   example from egg to hatching and from hatching to age 1: a named vector,
#'   or a matrix with one row per rate set and one named column per step.
#'   `fys` may then be left out; if given it must equal the product of the
#'   steps, so the steps apply to every newborn class alike. Matrices and
#'   growth rates use only the product. [project_year()] draws the steps in
#'   turn and returns the young alive after each.
#'
#' @return A list of class `"mpm_rates"` with elements `surv`, `to`, `prob`,
#'   `frac_repro`, `fec`, `fys`, `born_into`, `born_share`, `classes`,
#'   `lambda_ref`, `surv_repro` and `fys_steps`.
#'
#' @seealso [rate_matrix()], [rates_from_matrix()]
#'
#' @examples
#' # Nine juvenile ages and an adult class: the model of do_unroll()
#' rt <- rate_table(surv = c(rep(0.75, 9), 0.96), to = c(2:10, 10),
#'                  frac_repro = c(rep(0, 9), 1), fec = 1.5, fys = 0.45)
#' rt
#' lambda_mpm(rate_matrix(rt))
#'
#' # Three size classes; a survivor of class 1 stays, grows one class or two
#' to <- rbind(c(1, 2, 3), c(2, 3, NA), c(3, NA, NA))
#' prob <- rbind(c(0.5, 0.4, 0.1), c(0.6, 0.4, 0), c(1, 0, 0))
#' size <- rate_table(surv = c(0.3, 0.6, 0.8), to = to, prob = prob,
#'                    frac_repro = c(0, 0.5, 1), fec = c(0, 20, 60), fys = 0.02,
#'                    classes = c("small", "medium", "large"))
#' rate_matrix(size, parts = TRUE)
#'
#' @export
rate_table <- function(surv,to,prob=NULL,frac_repro=0,fec=0,fys=1,born_into=1L,born_share=1,
                       classes=NULL,lambda_ref=NULL,surv_repro=NULL,fys_steps=NULL){
  nofys = missing(fys)
  if(!is.matrix(surv)) surv = matrix(surv,1)
  C = ncol(surv)
  if(!is.matrix(to)) to = matrix(to,ncol=1)
  if(nrow(to)!=C) stop("'to' needs one row per class")
  storage.mode(to) = "integer"
  D = ncol(to); K = length(born_into)
  if(is.null(prob)){
    if(D>1) stop("'prob' is needed when a class has more than one destination")
    prob = array(1,c(1,C,1))
  }
  if(is.matrix(prob)) prob = array(prob,c(1,dim(prob)))
  if(length(dim(prob))!=3 || dim(prob)[2]!=C || dim(prob)[3]!=D)
    stop("'prob' needs dimensions rate set x class x destination")
  if(!is.matrix(frac_repro)) frac_repro = matrix(frac_repro,1,C,byrow=TRUE)
  if(!is.matrix(fec)) fec = matrix(fec,1,C,byrow=TRUE)
  if(!is.null(fys_steps)){
    if(!is.matrix(fys_steps)) fys_steps = matrix(fys_steps,1,dimnames=list(NULL,names(fys_steps)))
    if(is.null(colnames(fys_steps))) colnames(fys_steps) = paste0("step",seq_len(ncol(fys_steps)))
    if(nofys) fys = apply(fys_steps,1,prod)    # fys = product of the steps
  }
  if(!is.matrix(fys)) fys = matrix(fys,length(fys),K)
  if(!is.matrix(born_share)) born_share = matrix(born_share,1,K,byrow=TRUE)
  if(ncol(frac_repro)!=C || ncol(fec)!=C) stop("'frac_repro' and 'fec' need one column per class")
  if(!is.null(surv_repro)){
    if(!is.matrix(surv_repro)) surv_repro = matrix(surv_repro,1)
    if(ncol(surv_repro)!=C) stop("'surv_repro' needs one column per class")
  }
  if(ncol(fys)!=K || ncol(born_share)!=K) stop("'fys' and 'born_share' need one column per newborn class")

  nr = c(surv=nrow(surv),prob=dim(prob)[1],frac_repro=nrow(frac_repro),fec=nrow(fec),
         fys=nrow(fys),born_share=nrow(born_share),lambda_ref=length(lambda_ref),
         surv_repro=if(is.null(surv_repro)) 0 else nrow(surv_repro),
         fys_steps=if(is.null(fys_steps)) 0 else nrow(fys_steps))
  n = max(nr)
  bad = names(nr)[!nr%in%c(0,1,n)]
  if(length(bad)) stop("number of rate sets differs among elements: ",paste(bad,collapse=", "))
  rows = function(x) if(nrow(x)==n) x else x[rep(1,n),,drop=FALSE]
  surv = rows(surv); frac_repro = rows(frac_repro); fec = rows(fec)
  fys = rows(fys); born_share = rows(born_share)
  if(dim(prob)[1]!=n) prob = prob[rep(1,n),,,drop=FALSE]
  if(length(lambda_ref)==1) lambda_ref = rep(lambda_ref,n)
  if(!is.null(surv_repro)) surv_repro = rows(surv_repro)
  if(!is.null(fys_steps)) fys_steps = rows(fys_steps)

  if(is.null(classes)) classes = paste0("c",seq_len(C))
  if(!is.data.frame(classes)) classes = data.frame(name=as.character(classes),stringsAsFactors=FALSE)
  if(nrow(classes)!=C || !"name"%in%names(classes)) stop("'classes' needs one name per class")
  dimnames(surv) = dimnames(frac_repro) = dimnames(fec) = list(NULL,classes$name)
  if(!is.null(surv_repro)) dimnames(surv_repro) = list(NULL,classes$name)
  dimnames(prob) = list(NULL,classes$name,NULL)
  dimnames(to) = list(classes$name,NULL)

  x = structure(list(surv=surv,to=to,prob=prob,frac_repro=frac_repro,fec=fec,fys=fys,
                     born_into=as.integer(born_into),born_share=born_share,
                     classes=classes,lambda_ref=lambda_ref,surv_repro=surv_repro,
                     fys_steps=fys_steps), class="mpm_rates")
  check_rate_table(x)
  x
}

#' Check a rate table
#'
#' Internal helper. Stops with a message naming the element and the first
#' rate set and class at fault.
#'
#' @param x A rate table.
#' @param tol Tolerance on probabilities summing to 1.
#'
#' @return `x`, invisibly.
#'
#' @keywords internal
check_rate_table <- function(x,tol=1e-8){
  C = ncol(x$surv)
  where = function(bad){   # first rate set and class at fault
    w = which(bad,arr.ind=TRUE)[1,]
    paste0(" (rate set ",w[1],", ",if(length(w)>1) paste0("column ",w[2]) else "",")")
  }
  unit = function(v,nm){
    bad = !is.finite(v) | v<0 | v>1
    if(any(bad)) stop("'",nm,"' must be between 0 and 1",where(bad))
  }
  unit(x$surv,"surv"); unit(x$frac_repro,"frac_repro"); unit(x$fys,"fys")
  unit(x$prob,"prob"); unit(x$born_share,"born_share")
  if(!is.null(x$surv_repro)) unit(x$surv_repro,"surv_repro")
  if(!is.null(x$fys_steps)){
    unit(x$fys_steps,"fys_steps")
    bad = abs(x$fys-apply(x$fys_steps,1,prod))>tol
    if(any(bad)) stop("'fys' must equal the product of 'fys_steps' for every newborn class",where(bad))
  }
  bad = !is.finite(x$fec) | x$fec<0
  if(any(bad)) stop("'fec' must not be negative",where(bad))

  to = x$to; used = !is.na(to)
  if(any(to[used]<1 | to[used]>C)) stop("'to' must hold class numbers between 1 and ",C)
  if(any(rowSums(used)==0)) stop("every class needs at least one destination in 'to'")
  if(any(apply(to,1,function(r) anyDuplicated(r[!is.na(r)])>0))) stop("a class lists the same destination twice in 'to'")
  p = aperm(x$prob,c(2,3,1))    # class x destination x rate set
  if(any(p[rep(!used,dim(p)[3])]>0)) stop("'prob' must be 0 where 'to' is NA")
  bad = abs(rowSums(x$prob,dims=2)-1)>tol
  if(any(bad)) stop("'prob' must sum to 1 over the destinations of each class",where(bad))

  b = x$born_into
  if(!length(b) || anyNA(b) || any(b<1 | b>C) || anyDuplicated(b)) stop("'born_into' must hold distinct class numbers")
  bad = abs(rowSums(x$born_share)-1)>tol
  if(any(bad)) stop("'born_share' must sum to 1 over the newborn classes (rate set ",which(bad)[1],")")
  if(!is.null(x$lambda_ref) && (anyNA(x$lambda_ref) || any(x$lambda_ref<0))) stop("'lambda_ref' must not be negative")
  invisible(x)
}

#' Mean survival of each class
#'
#' Internal helper. Survival averaged over breeders and non-breeders:
#' `frac_repro * surv_repro + (1 - frac_repro) * surv`, or `surv` when
#' survival does not depend on breeding.
#'
#' @param x A rate table.
#'
#' @return Matrix with one row per rate set and one column per class.
#'
#' @keywords internal
surv_mean <- function(x){
  if(is.null(x$surv_repro)) return(x$surv)
  x$frac_repro*x$surv_repro + (1-x$frac_repro)*x$surv
}

#' Projection matrix of one rate set
#'
#' Builds the projection matrix of rate set `i` of a rate
#' table: the survival and transition part `U`, the reproduction part `F`,
#' or their sum.
#'
#' @param x A rate table.
#' @param i Integer. The rate set.
#' @param parts Logical. If `TRUE`, return `U` and `F` separately.
#'
#' @return A square numeric matrix with one row and column per class, or a
#'   list with elements `U` and `F`.
#'
#' @seealso [rate_table()]
#'
#' @examples
#' rt <- rate_table(surv = c(0.5, 0.9), to = c(2, 2), frac_repro = c(0, 1),
#'                  fec = 2, fys = 0.4)
#' rate_matrix(rt)
#' rate_matrix(rt, parts = TRUE)
#'
#' @export
rate_matrix <- function(x,i=1,parts=FALSE){
  C = ncol(x$surv); nm = x$classes$name
  U = F = matrix(0,C,C,dimnames=list(nm,nm))
  s = if(is.null(x$surv_repro)) x$surv[i,] else surv_mean(x)[i,]
  for(d in seq_len(ncol(x$to))){
    ok = which(!is.na(x$to[,d]))
    ij = cbind(x$to[ok,d],ok)
    U[ij] = U[ij] + s[ok]*x$prob[i,ok,d]    # U[to,from] = surv * prob
  }
  # F[born_into,from] = frac_repro * fec * born_share * fys
  F[x$born_into,] = outer(x$born_share[i,]*x$fys[i,], x$frac_repro[i,]*x$fec[i,])
  if(parts) list(U=U,F=F) else U+F
}

#' Rate table from projection matrices
#'
#' Backs the vital rates out of one or more projection matrices that are
#' already split into a survival and transition part `U` and a reproduction
#' part `F`. Survival of a class is its column sum in `U`; the destination
#' probabilities are the column of `U` divided by that sum.
#'
#' @details
#' A matrix in which the two parts have been added together is not accepted:
#' the parts cannot be recovered from the sum, and a population cannot be
#' simulated without them. Where the vital rates themselves are known,
#' [rate_table()] is the better starting point.
#'
#' `F` holds offspring per individual of each class, which is a product of
#' the share that breeds, the offspring per breeder and (in a pre-breeding
#' census) first-year survival. A matrix cannot tell these apart, so supply
#' `frac_repro` and `fys` if you know them. Otherwise every individual of a
#' class with offspring is taken to breed and `F` is taken as fecundity.
#'
#' The share of offspring entering each newborn class must be the same for
#' every parent class, so `F` must be the product of a column of shares and a
#' row of fertilities.
#'
#' @param U Square matrix, or a list of them (one per rate set): entry
#'   `[to, from]` is the probability of surviving and moving.
#' @param F Matrix or list of the same shape: offspring per individual.
#' @param fys First-year survival included in `F`: one value, or one per rate
#'   set. It is divided out of `F`. Leave at 1 to keep it inside fecundity.
#' @param frac_repro Share of each class that breeds: one value per class, or
#'   a matrix with one row per rate set. It is divided out of `F`. By default
#'   1 for every class with offspring.
#' @param classes Class labels, as for [rate_table()]. By default the row
#'   names of `U`.
#' @param tol Tolerance when checking that `F` has the required form.
#'
#' @return A rate table; see [rate_table()].
#'
#' @seealso [rate_table()], [rate_matrix()]
#'
#' @examples
#' U <- matrix(c(0.2, 0.3, 0,
#'               0,   0.5, 0.2,
#'               0,   0,   0.9), 3, 3)
#' F <- matrix(0, 3, 3)
#' F[1, ] <- c(0, 0.4, 1.2)
#' rt <- rates_from_matrix(U, F, fys = 0.4, frac_repro = c(0, 0.5, 1))
#' rt$surv
#' rt$fec
#' all.equal(unname(rate_matrix(rt)), U + F)
#'
#' @export
rates_from_matrix <- function(U,F,fys=1,frac_repro=NULL,classes=NULL,tol=1e-10){
  if(missing(F)) stop("give the survival/transition part 'U' and the reproduction part 'F' separately: they cannot be recovered from a matrix in which they are added together")
  if(!is.list(U)) U = list(U)
  if(!is.list(F)) F = list(F)
  n = length(U); C = nrow(U[[1]])
  if(length(F)!=n) stop("'U' and 'F' need the same number of matrices")
  if(any(sapply(c(U,F),function(m) !is.matrix(m) || any(dim(m)!=C)))) stop("all matrices must be square and the same size")
  fys = rep(fys,length.out=n)
  if(is.null(classes) && !is.null(rownames(U[[1]]))) classes = rownames(U[[1]])

  pat = Reduce(`|`,lapply(U,function(u) u>0))   # [to,from], over all rate sets
  D = max(colSums(pat),1)
  to = matrix(NA_integer_,C,D)
  for(k in 1:C){ w = which(pat[,k]); if(!length(w)) w = k; to[k,seq_along(w)] = w }
  surv = do.call(rbind,lapply(U,colSums))
  prob = array(0,c(n,C,D))
  for(i in 1:n) for(d in 1:D){
    ok = which(!is.na(to[,d]))
    prob[i,ok,d] = U[[i]][cbind(to[ok,d],ok)]/surv[i,ok]
  }
  dead = surv==0    # no survivors: the destination does not matter
  prob[,,1][dead] = 1; if(D>1) for(d in 2:D) prob[,,d][dead] = 0

  born = which(Reduce(`|`,lapply(F,function(f) rowSums(f)>0)))
  if(!length(born)) born = 1L
  share = fert = NULL
  for(i in 1:n){
    f = F[[i]]; tot = sum(f)
    sh = if(tot>0) rowSums(f)[born]/tot else c(1,rep(0,length(born)-1))
    ft = colSums(f)
    if(max(abs(f[born,,drop=FALSE]-outer(sh,ft)))>tol*max(1,max(f)))
      stop("the newborn class depends on the parent class in 'F' (rate set ",i,"): not supported")
    if(fys[i]==0 && tot>0) stop("'fys' is 0 but 'F' is not (rate set ",i,")")
    share = rbind(share,sh); fert = rbind(fert,if(tot>0) ft/fys[i] else ft)
  }
  if(is.null(frac_repro)) frac_repro = (fert>0)*1
  if(!is.matrix(frac_repro)) frac_repro = matrix(frac_repro,n,C,byrow=TRUE)
  if(any(fert>0 & frac_repro==0)) stop("'frac_repro' is 0 for a class that has offspring in 'F'")
  fec = ifelse(fert>0,fert/frac_repro,0)    # F = frac_repro * fec * fys
  rate_table(surv,to,prob,frac_repro=frac_repro,fec=fec,fys=fys,born_into=born,
             born_share=unname(share),classes=classes)
}

#' @export
print.mpm_rates <- function(x,...){
  cat("Rate table, pre-breeding census\n")
  cat("  ",nrow(x$surv)," rate set(s), ",ncol(x$surv)," classes, up to ",ncol(x$to),
      " destination(s) per class\n",sep="")
  cat("  newborns enter: ",paste(x$classes$name[x$born_into],collapse=", "),"\n",sep="")
  if(!is.null(x$fys_steps)) cat("  first-year survival in steps: ",paste(colnames(x$fys_steps),collapse=", "),"\n",sep="")
  invisible(x)
}

#' @export
`[.mpm_rates` <- function(x,i){
  y = unclass(x)
  for(k in c("surv","frac_repro","fec","fys","born_share")) y[[k]] = y[[k]][i,,drop=FALSE]
  y$prob = y$prob[i,,,drop=FALSE]
  if(!is.null(y$lambda_ref)) y$lambda_ref = y$lambda_ref[i]
  if(!is.null(y$surv_repro)) y$surv_repro = y$surv_repro[i,,drop=FALSE]
  if(!is.null(y$fys_steps)) y$fys_steps = y$fys_steps[i,,drop=FALSE]
  structure(y,class="mpm_rates")
}
