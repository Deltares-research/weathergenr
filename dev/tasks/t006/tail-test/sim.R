# Same scoring on independent days with a known tail: what a correct method would show.
suppressMessages(library(parallel)); cl <- makeCluster(3)
invisible(clusterEvalQ(cl, source("fit.R"))); clusterSetRNGStream(cl, 1)
for (xi in c(0, .1, .2)) {
  clusterExport(cl, "xi")
  r <- do.call(rbind, parLapply(cl, 1:240, function(i) {
    Y <- 100; n <- Y * 5
    e <- if (xi == 0) rexp(n) else (runif(n)^(-xi) - 1) / xi
    x <- runif(Y * 365, 0, 4.9); x[sample(length(x), n)] <- 5 + e
    score(matrix(x), rep(1:Y, each = 365), 20, 3)
  }))
  a <- aggregate(cbind(cnt, exp) ~ m + T, r, sum); a$ratio <- round(a$cnt / a$exp, 2)
  cat("true shape", xi, "\n")
  print(reshape(a[, c("m", "T", "ratio")], idvar = "m", timevar = "T", direction = "wide"), row.names = FALSE)
}
stopCluster(cl)
