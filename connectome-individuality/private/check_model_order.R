# Run from the repository root with the authorized analysis directory as argument.
source("private/discovery.R")
root <- commandArgs(TRUE)[1]
fig <- file.path(root,"figures","Figure1_refined","data")
read_half <- function(filename) {
  e <- new.env()
  key <- load(file.path(root,filename),e)
  stopifnot(length(key)==1)
  e[[key]]
}
for(n in c(100,400)) {
  stem <- if(n==100)"nmf_list_schaefer100_" else "nmf_list_"
  a <- read_half(paste0(stem,"18.rda"))
  b <- read_half(paste0(stem,"28.rda"))
  expected <- if(n==100)subset(read.csv(file.path(fig,"Fig1r_CrossAtlas_CDI.csv")),template=="Schaefer 100") else read.csv(file.path(fig,"Fig1n_CDI_Schaefer400.csv"))
  for(k in 3:8) {
    left <- NMF::basis(a[[k-1]])
    right <- NMF::basis(b[[k-1]])
    published <- expected$feature[expected$k==k]
    greedy <- cdi(left,right,"greedy")$CDI
    hungarian <- cdi(left,right)$CDI
    cat(sprintf("%d %d observed=%.6f greedy=%.6f Hungarian=%.6f\n",n,k,published,greedy,hungarian))
    stopifnot(length(published)==1,abs(greedy-published)<1e-10)
  }
}
