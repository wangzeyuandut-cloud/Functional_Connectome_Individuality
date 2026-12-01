source("core.R")
source("private/discovery.R")
set.seed(302)
args <- commandArgs(TRUE)
for(n in c(100,400)) {
  ids <- paste0("synthetic_",seq_len(n))
  if(length(args)) {
    bases <- readRDS(file.path(args[1],paste0("schaefer",n,".rds")))
    ids <- dimnames(bases)[[1]]
  } else {
    bases <- array(0,c(n,n,5),dimnames=list(ids,ids,basis_names))
    for(j in 1:5) {
      m <- matrix(0,n,n)
      m[upper.tri(m)] <- runif(n*(n-1)/2)
      bases[,,j] <- (m+t(m))*if(j==5)-1 else 1
    }
  }
  fc <- cor(matrix(rnorm(60*n),60,n))
  dimnames(fc) <- list(ids,ids)
  fit <- project_fc(fc,bases)
  mask <- upper.tri(fc)
  edges <- fc[mask]
  w <- sapply(1:5,function(j)bases[,,j][mask])
  reference <- c(solve(crossprod(w[,1:4]),crossprod(w[,1:4],pmax(edges,0))),
                 sum(w[,5]*pmin(edges,0))/sum(w[,5]^2))
  e <- max(abs(fit$expression-reference))
  r <- max(abs(fit$residual[mask]-(edges-w%*%reference)))
  stopifnot(e<1e-10,r<1e-10,all(diag(fit$residual)==0))
  cat(sprintf("%d parcels / %d edges: coefficient error %.3g, residual error %.3g\n",n,length(edges),e,r))
}
a <- matrix(rnorm(40),4,dimnames=list(letters[1:4],NULL))
stopifnot(identify(a,a)$accuracy==1)
a[2,] <- a[1,]
stopifnot(identify(a,a)$accuracy==.75, identify(a,a,TRUE)$accuracy==.5)
if(requireNamespace("clue",quietly=TRUE)){
  x <- matrix(runif(400),100)
  stopifnot(all(cdi(x,x[,c(3,1,4,2)])$permutation==c(2,4,1,3)))
}
if(requireNamespace("NMF",quietly=TRUE)){
  v <- matrix(runif(900,-1,1),30)
  fit <- derive(v,4)
  stopifnot(identical(dim(fit$H),c(4L,30L)),identical(dim(fit$W),c(30L,4L)),
            all(fit$H>=0),all(fit$W>=0),all(fit$antag_expression>=0))
}
