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
#'   For fecundity that changes with age, [do_unroll()] also accepts a data
#'   frame with columns `age` and `fec`: the fecundity of adults at those
#'   ages, interpolated linearly in between and constant beyond the first
#'   and last age listed.
#' @param t Stage durations in years. Usually a data frame with one row per
#'   juvenile stage: either one column (`dur`) for fixed duration, or three
#'   columns (`dur`, `min`, `max`) for variable durations, where `dur` is the
#'   mean, with an optional fourth column (`sd`) for the standard deviation
#'   (`NA` for the default; see [vari_dur()]). A fixed non-integer duration
#'   is treated by [do_unroll()] as a mix of the two neighbouring integer
#'   durations. To give the distribution of durations directly, `t` can
#'   instead be a list with one element per juvenile stage, each either a
#'   single number (fixed duration) or a data frame with columns `dur` (whole
#'   numbers of years) and `prob` (their probabilities, summing to 1), such
#'   as the output of [vari_dur()]. With one juvenile stage the data frame
#'   can be passed without wrapping it in a list.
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
  if (is.data.frame(f)) {
    if (!all(c("age","fec")%in%names(f)) || !is.numeric(f$age) || !is.numeric(f$fec) || nrow(f)==0 || anyNA(f$age) || anyNA(f$fec)){
      stop("fecundity by age must be a data frame with numeric columns 'age' and 'fec'")
    }
    if (any(f$age<1 | f$age%%1!=0) || anyDuplicated(f$age)){
      stop("the ages in a fecundity table must be distinct whole numbers of at least 1")
    }
    if (any(f$fec<0)){
      stop("fecundity must not be negative")
    }
  } else {
    if (length(f)!=1) {
      stop("fecundity must be a single value")
    }
    if (!is.numeric(f)){
      stop("fecundity must be numeric")
    }
    if (is.na(f) || f<0){
      stop("fecundity must not be negative")
    }
  }
  if (is.data.frame(t) && "prob"%in%names(t)) t = list(t)
  if (is.data.frame(t)) {
    if (ncol(t)==4 && all(is.na(t[[4]]))) t = t[1:3]
    if (!all(sapply(t,is.numeric))){
      stop("All columns of data frame 't' must be numeric")
    }
    if (!ncol(t)%in%c(1,3,4)){
      stop("Data frame 't' must have either 1 column or 3 columns (mean, min, and max duration), with an optional 4th (standard deviation)")
    }
    if (nrow(t)!=nrow(js)){
      stop("Data frames 'js' and 't' must have one row per juvenile stage")
    }
    if (anyNA(t[seq_len(min(ncol(t),3))]) || any(t[[1]]<=0)){
      stop("stage durations must be positive")
    }
    if (ncol(t)>=3 && any(t[[2]]>t[[1]] | t[[1]]>t[[3]])){
      stop("mean stage duration must lie between the minimum and maximum duration")
    }
    if (ncol(t)==4 && any(t[[4]]<0, na.rm=TRUE)){
      stop("the standard deviation of a stage duration must not be negative (NA for the default)")
    }
    tmax = sum(ceiling(t[[min(ncol(t),3)]]))
  } else if (is.list(t)) {
    if (length(t)!=nrow(js)){
      stop("'t' must have one element per juvenile stage (one row of 'js')")
    }
    tmax = 0
    for (x in t) {
      if (is.data.frame(x)) {
        if (!all(c("dur","prob")%in%names(x)) || !is.numeric(x$dur) || !is.numeric(x$prob) || nrow(x)==0 || anyNA(x$dur) || anyNA(x$prob)){
          stop("a stage duration distribution must be a data frame with numeric columns 'dur' and 'prob'")
        }
        if (any(x$dur<1 | x$dur%%1!=0) || anyDuplicated(x$dur)){
          stop("the durations in a stage duration distribution must be distinct whole numbers of at least 1")
        }
        if (any(x$prob<0) || abs(sum(x$prob)-1)>1e-6){
          stop("the probabilities in a stage duration distribution must be non-negative and sum to 1")
        }
        tmax = tmax + max(x$dur[x$prob>0])
      } else {
        if (!is.numeric(x) || length(x)!=1 || is.na(x) || x<=0){
          stop("each element of 't' must be a positive number or a data frame with columns 'dur' and 'prob'")
        }
        tmax = tmax + ceiling(x)
      }
    }
  } else {
    stop("Argument 't' must be a data frame, or a list with one element per juvenile stage")
  }
  if (ncol(as)==3){
    if (anyNA(as) || as$old_age%%1!=0 || as$max_age%%1!=0 || as$old_age>as$max_age){
      stop("'old_age' and 'max_age' must be whole numbers with old_age <= max_age")
    }
    if (as$max_age<=tmax){
      stop("'max_age' must be greater than the total duration of the juvenile stages")
    }
  }
}
