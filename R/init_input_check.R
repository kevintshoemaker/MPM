#' Validate inputs for MPM functions
#'
#' Checks that all arguments passed to the main MPM functions are of the
#' correct type and structure before any computation begins: survival rates
#' between 0 and 1, non-negative fecundity, positive stage durations with the
#' mean inside the minimum and maximum, one row per juvenile stage in `js`
#' and `t`, and, for senescence, whole-number `old_age <= max_age` with
#' `max_age` beyond the last juvenile age.
#'
#' @param fys Numeric scalar. First-year survival (birth to age 1). In a
#'   pre-breeding census model this is folded into the fertility term.
#' @param js Data frame of annual juvenile survival rates, one row per
#'   juvenile stage. Either one column (`mean`) for constant survival, or two
#'   columns (`mean`, `min`) when a survival ramp is requested, where `min`
#'   is the survival at the start of the stage and `NA` means start from the
#'   survival of the previous stage.
#' @param as Data frame of adult survival, with one row. Either one column
#'   (`mean`) or three columns (`mean`, `old_age`, `max_age`); the last two
#'   specify senescence and a maximum age.
#' @param f Numeric scalar. Annual fecundity: female offspring produced per
#'   adult female per year. Does **not** include first-year survival (that is
#'   handled via `fys`); the fertility entries of the matrix are `f * fys`.
#' @param t Data frame of stage durations in years, one row per juvenile
#'   stage. Either one column (`dur`) for fixed duration, or three columns
#'   (`dur`, `min`, `max`) for variable durations, where `dur` is the mean. A
#'   fixed non-integer duration is treated by [do_unroll()] as a mix of the
#'   two neighbouring integer durations.
#'
#' @details
#' [gen_scen()] builds `js`, `as` and `t` in the required form from plain
#' numbers.
#'
#' @return Invisibly returns `NULL`. Called for its side-effect of stopping
#'   with an informative error message if any input is invalid.
#'
#' @keywords internal

init_input_check <- function(fys,js,as,f,t){
  prob = function(x) all(x>=0 & x<=1, na.rm=TRUE)
  if (length(fys)!=1) {
    stop("first-year survival must be a single value")
  }
  if (!is.numeric(fys) || is.na(fys) || !prob(fys)) {
    stop("first-year survival must be a number between 0 and 1")
  }
  if (!is.data.frame(js)) {
    stop("Argument 'js' (juv surv) must be data frame")
  }
  if (!all(sapply(js,is.numeric))){
    stop("All columns of data frame 'js' must be numeric")
  }
  if (anyNA(js[[1]]) || !all(sapply(js,prob))){
    stop("juvenile survival must be between 0 and 1 (only 'min' may be NA)")
  }
  if (!is.data.frame(as)) {
    stop("Argument 'as' (adult surv) must be data frame")
  }
  if (nrow(as)!=1 || !all(sapply(as,is.numeric))){
    stop("Data frame 'as' must have one row and numeric columns")
  }
  if (!all(names(as)%in%c("mean","old_age","max_age")) || !"mean"%in%names(as) || !ncol(as)%in%c(1,3)){
    stop("Data frame 'as' must have either 1 column (mean) or 3 columns (mean, old_age, max_age)")
  }
  if (is.na(as$mean) || !prob(as$mean)){
    stop("adult survival must be between 0 and 1")
  }
  if (length(f)!=1) {
    stop("fecundity must be a single value")
  }
  if (!is.numeric(f)){
    stop("fecundity must be numeric")
  }
  if (is.na(f) || f<0){
    stop("fecundity must not be negative")
  }
  if (!is.data.frame(t)) {
    stop("Argument 't' must be a data frame")
  }
  if (!all(sapply(t,is.numeric))){
    stop("All columns of data frame 't' must be numeric")
  }
  if (!ncol(t)%in%c(1,3)){
    stop("Data frame 't' must have either 1 column or 3 columns (mean, min, and max duration)")
  }
  if (nrow(t)!=nrow(js)){
    stop("Data frames 'js' and 't' must have one row per juvenile stage")
  }
  if (anyNA(t) || any(t[[1]]<=0)){
    stop("stage durations must be positive")
  }
  if (ncol(t)==3 && any(t[[2]]>t[[1]] | t[[1]]>t[[3]])){
    stop("mean stage duration must lie between the minimum and maximum duration")
  }
  if (ncol(as)==3){
    if (anyNA(as) || as$old_age%%1!=0 || as$max_age%%1!=0 || as$old_age>as$max_age){
      stop("'old_age' and 'max_age' must be whole numbers with old_age <= max_age")
    }
    if (as$max_age<=sum(ceiling(t[[ncol(t)]]))){
      stop("'max_age' must be greater than the total duration of the juvenile stages")
    }
  }
}
