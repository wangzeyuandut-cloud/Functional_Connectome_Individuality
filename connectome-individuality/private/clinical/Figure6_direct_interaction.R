a <- grep('^--file=',commandArgs(),value=TRUE)
if(length(a) && file.exists(sub('^--file=','',a[1]))) setwd(dirname(normalizePath(sub('^--file=','',a[1]))))
# Run from figure6_refined. All tests use one cluster per participant.
library(sandwich)
d <- readRDS("../data/participant_gradient_scores.rds")
w <- read.csv("../data/fixed_gradient_weights.csv")
d <- subset(d, group == "mdd" & visit %in% c("8 weeks", "1 year"))
ids <- intersect(d$sample[d$visit == "8 weeks"], d$sample[d$visit == "1 year"])
d <- d[d$sample %in% ids, ]
stopifnot(length(ids) == 147, all(table(d$sample, d$visit) == 1))
long <- do.call(rbind, lapply(seq_len(nrow(w)), function(j)
  data.frame(id = d$sample, year = as.integer(d$visit == "1 year"),
             basis = w$basis[j], sa = w$SA_z[j], change = d[[paste0("abs", j)]])))
stopifnot(nrow(long) == 1470, all(is.finite(long$change)))
df <- length(ids) - 1
interaction_test <- function(model, name) {
  v <- vcovCL(model, cluster = long$id, type = "HC0", cadjust = TRUE)
  i <- grep(":", names(coef(model)))
  b <- coef(model)[i]
  cov <- v[i, i, drop = FALSE]
  k <- length(i)
  f <- drop(crossprod(b, solve(cov, b))) / k
  se <- if(k == 1) sqrt(cov[1, 1]) else NA_real_
  estimate <- if(k == 1) unname(b) else NA_real_
  data.frame(model = name, participants = length(ids), observations = nrow(long),
             df1 = k, df2 = df, F = f, p = pf(f, k, df, lower.tail = FALSE),
             estimate, low = estimate - qt(.975, df)*se,
             high = estimate + qt(.975, df)*se)
}
# Saturated time-by-basis means, followed by the continuous SA trend model.
categorical <- lm(change ~ year * factor(basis), data = long)
linear <- lm(change ~ year * sa, data = long)
out <- rbind(interaction_test(categorical, "Time x basis (categorical)"),
             interaction_test(linear, "Time x SA (continuous)"))
print(out)
write.csv(out, "../data/results/Figure6_direct_interaction.csv", row.names = FALSE)
