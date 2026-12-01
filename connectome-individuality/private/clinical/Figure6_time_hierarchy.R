a <- grep('^--file=',commandArgs(),value=TRUE)
if(length(a) && file.exists(sub('^--file=','',a[1]))) setwd(dirname(normalizePath(sub('^--file=','',a[1]))))
# Run from the figure6_refined directory. Positive SA coordinates are transmodal.
d <- readRDS("../data/participant_gradient_scores.rds")
w <- read.csv("../data/fixed_gradient_weights.csv")
week <- subset(d, group == "mdd" & visit == "8 weeks")
year <- subset(d, group == "mdd" & visit == "1 year")
ids <- intersect(week$sample, year$sample)
stopifnot(!anyDuplicated(week$sample), !anyDuplicated(year$sample), length(ids) == 147)
cols <- paste0("abs", 1:5)
a <- as.matrix(week[match(ids, week$sample), cols])
b <- as.matrix(year[match(ids, year$sample), cols])
stopifnot(all(is.finite(a)), all(is.finite(b)))
contrast <- function(weights, label) {
  x <- drop(a %*% weights)
  y <- drop(b %*% weights)
  vals <- list(week8 = x, year1 = y, year1_minus_week8 = y - x)
  do.call(rbind, lapply(names(vals), function(time) {
    fit <- t.test(vals[[time]])
    data.frame(contrast = label, time, n = length(x), estimate = mean(vals[[time]]),
               low = fit$conf.int[1], high = fit$conf.int[2], t = unname(fit$statistic),
               df = unname(fit$parameter), p = fit$p.value)
  }))
}
results <- rbind(contrast(w$SA_z / sum(w$SA_z^2), "Continuous SA slope"),
                 contrast(c(.5, .5, 0, -.5, -.5), "Transmodal minus unimodal"))
write.csv(results, "../data/results/Figure6_time_hierarchy_results.csv", row.names = FALSE)
print(results, row.names = FALSE)
