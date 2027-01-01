# Movement among populations ---------------------------------

#' Move animals among populations
#'
#' Moves whole animals among a few named populations. Each animal has one
#' outcome: it stays, it moves to one other population, or it leaves the
#' populations altogether. Movement is a step of its own, separate from
#' survival and reproduction ([project_step()]); the probabilities are those
#' of animals alive when the step is applied.
#'
#' `move` can take two forms.
#'
#' * A data frame with one row per route: `from` and `to` (population names
#'   or numbers), `prob`, and optionally `class` (class names or numbers).
#'   A row without a class, or with `class = NA`, applies to every class.
#'   `to = NA` is a route out of the populations: those animals are lost.
#'   Animals not sent anywhere stay.
#' * An array of probabilities by origin, destination and class, with the
#'   probability of staying on the diagonal. If the probabilities of an
#'   origin and class sum to less than 1, the remainder is lost.
#'
#' A typical use is in the `after` step of [project_from_rates()], where the
#' year's recruits (`recruits` in the result of [project_step()]) can be
#' moved with one set of probabilities and older animals with another.
#'
#' The function loops over populations and classes, so it suits tens of
#' populations, not a lattice of thousands of cells.
#'
#' @param N Matrix of whole numbers, one row per population and one column
#'   per class, with population names as row names and class names as
#'   column names if `move` uses names.
#' @param move Movement probabilities: a data frame or an array (see
#'   Details).
#'
#' @return A list with `N`, the numbers after movement; `moved`, an array of
#'   the numbers by origin, destination and class (those that stayed are on
#'   the diagonal); and `lost`, the numbers that left, by origin and class.
#'
#' @seealso [project_step()], [project_from_rates()]
#'
#' @examples
#' N <- rbind(lake = c(juv = 0, adult = 200), creek = c(juv = 500, adult = 40))
#' # a fifth of creek juveniles move to the lake; a tenth of creek adults leave
#' move <- data.frame(from = "creek", to = c("lake", NA),
#'                    class = c("juv", "adult"), prob = c(0.2, 0.1))
#' set.seed(1)
#' m <- move_year(N, move)
#' m$N
#' m$lost
#' @export
move_year <- function(N,move){
  if(!is.matrix(N) || !is.numeric(N) || anyNA(N) || any(N<0) || any(N!=floor(N)))
    stop("'N' must be a matrix of whole numbers that are not negative, populations by classes")
  P = nrow(N); C = ncol(N)
  pn = if(is.null(rownames(N))) paste0("pop",seq_len(P)) else rownames(N)
  cn = if(is.null(colnames(N))) paste0("c",seq_len(C)) else colnames(N)
  ref = function(v,names,what){    # names or numbers to positions
    i = if(is.character(v) || is.factor(v)) match(as.character(v),names) else as.integer(v)
    bad = (is.na(i) & !is.na(v)) | (!is.na(i) & (i<1 | i>length(names)))
    if(any(bad)) stop("'move': no such ",what,": ",as.character(v)[which(bad)[1]])
    i
  }
  if(is.data.frame(move)){
    if(!all(c("from","to","prob")%in%names(move))) stop("'move' needs columns 'from', 'to' and 'prob'")
    if(anyNA(move$prob) || any(move$prob<0 | move$prob>1)) stop("'move': 'prob' must be between 0 and 1")
    f = ref(move$from,pn,"population"); t = ref(move$to,pn,"population")
    if(anyNA(f)) stop("'move': 'from' must not be NA")
    if(any(f==t,na.rm=TRUE)) stop("'move': a route needs different 'from' and 'to'; animals not sent anywhere stay")
    cl = if(is.null(move$class)) rep(NA_integer_,nrow(move)) else ref(move$class,cn,"class")
    pr = array(0,c(P,P+1,C))    # destination P+1 = lost
    for(r in seq_len(nrow(move))){
      cc = if(is.na(cl[r])) seq_len(C) else cl[r]
      d = if(is.na(t[r])) P+1 else t[r]
      if(any(pr[f[r],d,cc]>0)) stop("'move': a route is listed twice (row ",r,")")
      pr[f[r],d,cc] = move$prob[r]
    }
    out = apply(pr,c(1,3),sum)
    if(any(out>1+1e-8)) stop("'move': probabilities of leaving sum to more than 1 (population ",pn[which(out>1+1e-8,arr.ind=TRUE)[1,1]],")")
    for(i in seq_len(P)) pr[i,i,] = pmax(0,1-out[i,])
  } else {
    if(!is.array(move) || length(dim(move))!=3 || any(dim(move)!=c(P,P,C)))
      stop("'move' must be a data frame of routes, or an array of ",P," origins by ",P," destinations by ",C," classes")
    if(anyNA(move) || any(move<0)) stop("'move': probabilities must not be negative")
    tot = apply(move,c(1,3),sum)
    if(any(tot>1+1e-8)) stop("'move': probabilities sum to more than 1 (population ",pn[which(tot>1+1e-8,arr.ind=TRUE)[1,1]],")")
    pr = array(0,c(P,P+1,C)); pr[,1:P,] = move
    pr[,P+1,] = pmax(0,1-tot)
  }
  moved = array(0,c(P,P,C),list(from=pn,to=pn,class=cn))
  lost = matrix(0,P,C,dimnames=list(pn,cn))
  for(i in seq_len(P)) for(c in which(N[i,]>0)){
    p = pr[i,,c]
    m = if(p[i]==1) replace(numeric(P+1),i,N[i,c]) else stats::rmultinom(1,N[i,c],p)[,1]
    moved[i,,c] = m[1:P]; lost[i,c] = m[P+1]
  }
  new = apply(moved,c(2,3),sum)
  dimnames(new) = dimnames(N)
  list(N=new,moved=moved,lost=lost)
}
