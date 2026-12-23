# Exploratory, after the test: fixed shapes, tail uncertainty, and the size of the miss in the 100-year amount.
library(parallel)
src <- readLines("gauge.R"); eval(parse(text = src[2:16]))   # candidate list and read_gauge()
I <- readRDS("gauge.rds")$I
SH <- c(.08, .114, .14, .16, .18, .20, .25)
one <- function(v, yr, blk = 20, k = 3) {
  Y <- max(yr); W <- Y - blk; out <- list(); FAC <- seq(.8, 2, .02)
  for (b in 1:(Y %/% blk)) {
    inb <- yr > (b - 1) * blk & yr <= b * blk; x <- v[inb]
    u <- sort(x, decreasing = TRUE)[blk * k + 1]; e <- x[x > u] - u; n <- length(e); r <- n / blk; P <- prof(e)
    w <- v[!inb]; big <- w[w > u]; nd <- length(w)
    q <- sapply(SH, function(s) lev(u, sigat(P, s), s, r, TT)); colnames(q) <- paste0("fixed ", SH)
    # Predictive levels: average the exceedance rate over plausible shapes and scales
    for (sd in c(.045, .1)) {
      lw <- -P[, 1] - (XI - .114)^2 / (2 * sd^2); lw[P[, 1] > 1e9] <- -Inf; pw <- exp(lw - max(lw))
      i <- sample(length(XI), 400, TRUE, pw); xi <- XI[i] + runif(400, -.01, .01)
      s <- exp(P[i, 2] + rnorm(400) / sqrt(n)); rr <- rgamma(400, n + .5) / blk
      rate <- function(z) mean(rr * ifelse(abs(xi) < 1e-6, exp(-(z - u) / s), pmax(1 + xi * (z - u) / s, 0)^(-1 / xi)))
      q <- cbind(q, sapply(TT, function(T) uniroot(function(z) log(rate(z) * T), c(u, u + 400 * mean(e)))$root))
      colnames(q)[ncol(q)] <- paste("uncertain, pull", sd)
    }
    for (m in colnames(q)) {
      p <- 1 / (TT * 365); z <- q[, m]
      loss <- sapply(1:3, function(i) (1 - p[i]) * sum(pmax(big - z[i], 0)) + p[i] * (nd * z[i] - sum(pmin(w, z[i])))) / mean(e) / W
      d <- data.frame(m, T = TT, cnt = sapply(z, function(a) sum(big > a)), exp = W / TT, loss)
      # exceedances of the 100-year level multiplied by each factor
      out[[length(out) + 1]] <- cbind(d, t(sapply(z, function(a) sapply(FAC, function(f) sum(big > a * f)))))
    }
  }
  do.call(rbind, out)
}
cl <- makeCluster(10); invisible(clusterEvalQ(cl, source("fit.R"))); clusterSetRNGStream(cl, 1)
clusterExport(cl, c("read_gauge", "one", "SH"))
R <- do.call(rbind, parLapplyLB(cl, I$id, function(id) {d <- read_gauge(id); cbind(site = id, one(d$v, d$y))})); stopCluster(cl)
saveRDS(R, "explore.rds"); options(width = 150)
al <- abs(I$lat); trop <- I$id[al < 23.5 & I$ann >= 400]; set.seed(1); half <- sample(I$id, 155)
show <- function(d) {
  a <- function(T) {e <- d[d$T == T, ]; tapply(e$cnt, e$m, sum) / tapply(e$exp, e$m, sum)}
  e <- d[d$T == 100, ]; F <- rowsum(as.matrix(e[, 7:ncol(e)]), e$m) / as.vector(rowsum(e$exp, e$m)); FAC <- seq(.8, 2, .02)
  data.frame(T20 = a(20), T50 = a(50), T100 = a(100), loss100 = tapply(e$loss, e$m, mean),
             amount_factor = apply(F, 1, function(y) if (min(y) > 1) NA else approx(y, FAC, 1, ties = mean)$y)) |> round(3)
}
cat("ALL\n"); print(show(R)); cat("\nHALF A (to choose)\n"); print(show(R[R$site %in% half, ])); cat("\nHALF B (to check)\n"); print(show(R[!R$site %in% half, ]))
cat("\nTROPICS", length(trop), "sites\n"); print(show(R[R$site %in% trop, ])); cat("\nOTHER\n"); print(show(R[!R$site %in% trop, ]))
print(table(substr(trop, 1, 2)))
