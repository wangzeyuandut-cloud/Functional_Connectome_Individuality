# Columns are authorized scans. Rows are strict upper-triangle edges in R order.
derive <- function(v,k) {
  stopifnot(is.matrix(v),all(is.finite(v)),max(abs(v))<=1,k %in% 3:8)
  fit <- NMF::nmf(pmax(v,0),rank=k,nrun=5,seed=123,.options="-p")
  b <- 25*rowMeans(pmin(v,0))
  stopifnot(any(b<0))
  list(W=NMF::basis(fit),H=NMF::coef(fit),antag=b,
       antag_expression=crossprod(b,pmin(v,0))/sum(b*b))
}

cdi <- function(left,right,method=c("hungarian","greedy")) {
  method <- match.arg(method)
  stopifnot(identical(dim(left),dim(right)), ncol(left)>=2)
  r <- cor(left,right)
  stopifnot(all(is.finite(r)))
  if(method=="hungarian") {
    perm <- as.integer(clue::solve_LSAP(r-min(r),maximum=TRUE))
  } else {
    tmp <- r
    perm <- integer(ncol(r))
    for(j in seq_along(perm)) {
      pair <- arrayInd(which.max(tmp),dim(tmp))
      perm[pair[1]] <- pair[2]
      tmp[pair[1],] <- -Inf
      tmp[,pair[2]] <- -Inf
    }
  }
  aligned <- r[,perm]
  list(permutation=perm, CDI=min(diag(aligned))-max(aligned[row(aligned)!=col(aligned)]))
}
