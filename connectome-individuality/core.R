basis_names <- c("assoc", "inter", "uni_high", "uni_low", "antag")

project_fc <- function(fc, bases) {
  n <- nrow(fc)
  stopifnot(n %in% c(100,400), identical(dim(fc), c(n,n)),
            identical(dim(bases), c(n,n,5L)), all(is.finite(fc)),
            all(is.finite(bases)), isSymmetric(fc), max(abs(fc)) <= 1+1e-10,
            identical(dimnames(bases)[[3]], basis_names),
            !is.null(rownames(fc)), !anyDuplicated(rownames(fc)),
            identical(dimnames(fc),dimnames(bases)[1:2]),
            identical(rownames(fc),colnames(fc)))
  mask <- upper.tri(fc)
  templates <- vapply(1:5,function(j) {
    m <- bases[,,j]
    stopifnot(isSymmetric(m), all(diag(m)==0))
    m[mask]
  },numeric(sum(mask)))
  w <- templates[,1:4]
  b <- templates[,5]
  stopifnot(min(w)>=0, max(b)<=0, min(b)<0, qr(w)$rank==4)
  v <- fc[mask]
  h <- c(qr.solve(w,pmax(v,0)),sum(b*pmin(v,0))/sum(b*b))
  fitted <- fc * 0
  fitted[mask] <- templates %*% h
  fitted <- fitted+t(fitted)
  residual <- fc-fitted
  diag(residual) <- 0
  list(expression=setNames(as.numeric(h),basis_names), reconstruction=fitted,residual=residual)
}

identify <- function(a,b,strict=FALSE) {
  stopifnot(identical(dim(a),dim(b)),nrow(a)>1,identical(rownames(a),rownames(b)),
            !is.null(rownames(a)),!anyDuplicated(rownames(a)),identical(colnames(a),colnames(b)))
  s <- cor(t(a),t(b))
  stopifnot(all(is.finite(s)))
  score <- function(m) {
    self <- diag(m)
    best <- apply(m,1,max)
    credit <- (self==best)/rowSums(m==best)
    diag(m) <- -Inf
    margin <- self-apply(m,1,max)
    data.frame(credit=if(strict) as.numeric(margin>0) else credit, margin)
  }
  forward <- score(s)
  reverse <- score(t(s))
  list(forward=forward,reverse=reverse,accuracy=mean(c(forward$credit,reverse$credit)))
}
