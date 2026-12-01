args <- commandArgs(TRUE)
root <- args[1]
dest <- args[2]
setwd(root)
obj <- readRDS("figures/Figure1_refined/data/existing_full_basis_matrices.rds")
get_obj <- function(f) {
  e <- new.env()
  keys <- load(f,e)
  stopifnot(length(keys)==1)
  e[[keys]]
}
for(n in c(100L,400L)){
  small <- n==100L
  mats <- obj[[as.character(n)]]
  idx <- if(small)c(1,2,4,3) else c(2,3,1,4)
  f <- if(small)"nmf_list_schaefer100_all8.rda" else "nmf_list_all8.rda"
  w <- NMF::basis(get_obj(f)[[3]])[,idx]
  mask <- upper.tri(matrix(0,n,n))
  stopifnot(all(w==sapply(mats,function(m)m[mask])),all(w>=0))
  mag <- get_obj(if(small)"neg_basis_schaefer100.rda" else "neg_basis.rda")
  neg <- matrix(0,n,n)
  neg[mask] <- if(small)-mag else mag
  neg <- neg+t(neg)
  if(small)stopifnot(max(abs(as.matrix(read.csv("schaefer100_bases.csv"))[,idx]-w))<1e-12,max(abs(read.csv("schaefer100_neg_basis.csv")[[1]]-mag))<1e-12)
  if(!small)stopifnot(all(neg==obj$antagonistic))
  stopifnot(max(neg)==0,min(neg)<0)
  labels <- get_obj(if(small)"../Shaefer100.rda" else "schaefer400.rda")
  stopifnot(all(labels$ROI.Label==seq_len(n)),!anyDuplicated(labels$ROI.Name))
  bases <- array(0,c(n,n,5),dimnames=list(as.character(labels$ROI.Name),as.character(labels$ROI.Name),c("assoc","inter","uni_high","uni_low","antag")))
  for(j in 1:5)bases[,,j] <- if(j<5)mats[[j]] else neg
  stopifnot(all(is.finite(bases)),all(vapply(1:5,function(j)isSymmetric(unname(bases[,,j]))&&all(diag(bases[,,j])==0),logical(1))))
  saveRDS(bases,file.path(dest,paste0("schaefer",n,".rds")),version=2)
}
