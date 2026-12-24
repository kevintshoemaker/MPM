# Rates by age ---------------------------------

#' Rate table from rates by age
#'
#' Internal core of the age-based (unrolled) models. Takes survival, the share
#' mature and fecundity at each whole age, and returns a [rate_table()] with
#' one class per age. [do_unroll()] turns its stage inputs into these three
#' and calls this function.
#'
#' @details
#' Juveniles and adults of the same age share one class: `surv` is the
#' survival of the class as a whole, and `mature` is the share of it that
#' breeds.
#'
#' @param surv Survival from each age to the next: a vector over ages 1, 2,
#'   ..., or a matrix with one row per rate set.
#' @param mature Share mature at each age, in the same form.
#' @param fec Fecundity of a mature individual at each age, in the same form.
#' @param fys First-year survival: one value, or one per rate set.
#' @param loop Logical. If `TRUE` the last class holds all older individuals,
#'   which survive at the last value of `surv`. If `FALSE` the last age is the
#'   maximum age.
#' @param check Logical. Check the result with [check_rate_table()]; turned
#'   off by [do_unroll()], whose inputs are already checked.
#' @param surv_repro Optional. Survival by age of the animals that breed, in
#'   the same form as `surv`, which is then the survival of the rest.
#'
#' @return A rate table with classes `age1`, `age2`, ....
#'
#' @keywords internal
rates_age <- function(surv,mature,fec,fys,loop=TRUE,check=TRUE,surv_repro=NULL){
  mat = function(x) if(is.matrix(x)) x else matrix(x,1)
  surv = mat(surv); mature = mat(mature); fec = mat(fec)
  A = ncol(surv); n = max(nrow(surv),nrow(mature),nrow(fec),length(fys))
  if(ncol(mature)!=A || ncol(fec)!=A) stop("'surv', 'mature' and 'fec' need one value per age")
  rows = function(x){
    if(!nrow(x)%in%c(1,n)) stop("number of rate sets differs among 'surv', 'mature', 'fec' and 'fys'")
    if(nrow(x)==n) x else x[rep(1,n),,drop=FALSE]
  }
  surv = rows(surv); mature = rows(mature); fec = rows(fec); fys = rows(matrix(fys,ncol=1))
  if(!loop) surv[,A] = 0
  if(!is.null(surv_repro)){
    surv_repro = rows(mat(surv_repro))
    if(ncol(surv_repro)!=A) stop("'surv_repro' needs one value per age")
    if(!loop) surv_repro[,A] = 0
    dimnames(surv_repro) = list(NULL,paste0("age",1:A))
  }
  nm = paste0("age",1:A)
  dimnames(surv) = dimnames(mature) = dimnames(fec) = list(NULL,nm)
  x = structure(list(surv=surv, to=matrix(c(2:A,A),A,1,dimnames=list(nm,NULL)),
                     prob=array(1,c(n,A,1),list(NULL,nm,NULL)), frac_repro=mature, fec=fec, fys=fys,
                     born_into=1L, born_share=matrix(1,n,1),
                     classes=structure(list(name=nm,age=1:A),class="data.frame",row.names=c(NA,-A)),
                     lambda_ref=NULL, surv_repro=surv_repro, fys_steps=NULL), class="mpm_rates")
  if(check) check_rate_table(x)
  x
}
