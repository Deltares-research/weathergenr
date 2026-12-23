# How strongly should a grid's own shape count against the global value of 0.114? Exploratory, after the tail test.
# "one site": the cells' log-likelihoods are averaged, so the grid counts as one site.
# "jackknife": the grid shape is weighted by its jackknife error, as in fit.R.
# "uncertain": the level averages over shape and scale, as when each realization gets its own tail.
library(parallel)
regs <- readLines("regions.txt"); regs <- sub(" .*", "", regs)
cl <- makeCluster(length(regs)); invisible(clusterEvalQ(cl, {library(ncdf4); source("fit.R")})); clusterSetRNGStream(cl, 1)
R <- do.call(rbind, parLapply(cl, regs, function(r) {
  x <- NULL; yr <- NULL
  for (y in 1948:2006) {
    n <- nc_open(sprintf("cpc/%s_%d.nc", r, y)); v <- ncvar_get(n, "precip"); nc_close(n)
    m <- t(matrix(v, prod(dim(v)[1:2]), dim(v)[3])); if (nrow(m) == 366) m <- m[-60, ]
    x <- rbind(x, m); yr <- c(yr, rep(y - 1947L, nrow(m)))
  }
  x <- x[, colSums(is.na(x)) == 0]; blk <- 20; k <- 3; W <- 59 - blk; out <- list()
  for (b in 1:2) {
    inb <- yr > (b - 1) * blk & yr <= b * blk; ye <- yr[inb]
    F <- lapply(seq_len(ncol(x)), function(j) {
      v <- x[inb, j]; u <- sort(v, decreasing = TRUE)[blk * k + 1]; i <- which(v > u); e <- v[i] - u
      list(u = u, e = e, ye = ye[i], P = prof(e), r = length(e) / blk)
    })
    L <- Reduce(`+`, lapply(F, function(f) f$P[, 1])); g <- pick(L)
    jk <- sapply(0:4, function(h) pick(Reduce(`+`, lapply(F, function(f) prof(f$e[(f$ye %% 5) != h])[, 1]))))
    se <- sqrt(4 / 5 * sum((jk - mean(jk))^2)); one <- L / length(F)
    xi <- c(fixed = .114, jackknife = (g / se^2 + .114 / .045^2) / (1 / se^2 + 1 / .045^2), "one site" = pick(one, .045))
    lw <- -one - (XI - .114)^2 / (2 * .045^2); lw[one > 1e9] <- -Inf
    i <- sample(length(XI), 400, TRUE, exp(lw - max(lw))); xs <- XI[i] + runif(400, -.01, .01); dl <- rnorm(400)
    for (j in seq_along(F)) {
      f <- F[[j]]; w <- x[!inb, j]
      q <- sapply(xi, function(a) lev(f$u, sigat(f$P, a), a, f$r, TT))
      s <- exp(f$P[i, 2] + dl / sqrt(length(f$e)))
      rate <- function(z) f$r * mean(ifelse(abs(xs) < 1e-6, exp(-(z - f$u) / s), pmax(1 + xs * (z - f$u) / s, 0)^(-1 / xs)))
      q <- cbind(q, "one site, uncertain" = sapply(TT, function(T) uniroot(function(z) log(rate(z) * T), c(f$u, f$u + 400 * mean(f$e)))$root))
      for (m in colnames(q)) out[[length(out) + 1]] <- data.frame(reg = r, b, m, T = TT, exp = W / TT, cnt = sapply(q[, m], function(a) sum(w > a)),
                                                                  xi = if (m %in% names(xi)) xi[[m]] else mean(xs))
    }
  }
  do.call(rbind, out)
}))
stopCluster(cl); options(width = 150)
ratio <- function(by) round(tapply(R$cnt, by, sum) / tapply(R$exp, by, sum), 2)
print(ratio(list(R$m, R$T))); cat("\n100 years, by region\n"); h <- R$T == 100; R <- R[h, ]; print(ratio(list(R$m, R$reg)))
cat("\nmean shape\n"); print(round(tapply(R$xi, R$m, mean), 3))
