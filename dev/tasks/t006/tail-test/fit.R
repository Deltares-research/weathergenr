# Generalized Pareto fits by profile likelihood on a grid of shapes, and scoring on withheld years.
XI <- seq(-.4, .8, .02)
nll1 <- function(ls, xi, y) {
  s <- exp(ls)
  if (abs(xi) < 1e-6) return(length(y) * ls + sum(y) / s)
  a <- 1 + xi * y / s
  if (min(a) <= 0) return(1e10)
  length(y) * ls + (1 / xi + 1) * sum(log(a))
}
prof <- function(y) {
  m <- log(mean(y))
  t(sapply(XI, function(x) {
    lo <- if (x < 0) max(m - 2, log(-x * max(y)) + 1e-6) else m - 2
    o <- optimize(nll1, c(lo, max(lo + .5, m + 1.5)), xi = x, y = y)
    c(o$objective, o$minimum)
  }))
}
sigat <- function(P, xi) exp(approx(XI, P[, 2], xi, rule = 2)$y)
pick <- function(ll, sd = NULL) {
  v <- ll
  if (!is.null(sd)) v <- v + (XI - .114)^2 / (2 * sd^2)
  i <- which.min(v)
  if (i > 1 && i < length(XI)) {
    a <- v[i - 1]; b <- v[i]; c <- v[i + 1]
    if (is.finite(a + c) && max(a, c) < 1e9) return(XI[i] + .01 * (a - c) / (a - 2 * b + c))
  }
  XI[i]
}
lev <- function(u, s, xi, r, T) u + if (abs(xi) < 1e-6) s * log(r * T) else s * ((r * T)^xi - 1) / xi
TT <- c(20, 50, 100)

# x: matrix day x site; yr: year index of each day (1..Y). One row per block, method, level and site.
score <- function(x, yr, blk, k, pool = FALSE, site = seq_len(ncol(x))) {
  Y <- max(yr); nb <- Y %/% blk; out <- list(); n <- blk * k; W <- Y - blk
  for (b in 1:nb) {
    inb <- yr > (b - 1) * blk & yr <= b * blk
    fits <- lapply(seq_len(ncol(x)), function(j) {
      v <- x[inb, j]; ye <- yr[inb]
      u <- sort(v, decreasing = TRUE)[n + 1]
      i <- which(v > u); e <- v[i] - u
      list(u = u, e = e, ye = ye[i], P = prof(e), r = length(e) / blk)
    })
    if (pool) {
      g <- pick(Reduce(`+`, lapply(fits, function(f) f$P[, 1])))
      # Jackknife over groups of years, so that dependent cells do not count as independent
      gr <- sapply(0:4, function(h) pick(Reduce(`+`, lapply(fits, function(f) prof(f$e[(f$ye %% 5) != h])[, 1]))))
      se <- sqrt(4 / 5 * sum((gr - mean(gr))^2))
      sh <- function(sd) (g / se^2 + .114 / sd^2) / (1 / se^2 + 1 / sd^2)
    }
    for (j in seq_along(fits)) {
      f <- fits[[j]]
      own <- pick(f$P[, 1])
      xi <- if (pool) {
        c(exponential = 0, own = own, shared = g, pull.045 = sh(.045), pull.1 = sh(.1), fixed = .114)
      } else {
        c(exponential = 0, own = own, pull.045 = pick(f$P[, 1], .045), pull.1 = pick(f$P[, 1], .1), fixed = .114)
      }
      w <- x[!inb, j]; big <- w[w > f$u]; sc <- mean(f$e); nd <- length(w)
      for (m in names(xi)) {
        s <- sigat(f$P, xi[[m]]); q <- lev(f$u, s, xi[[m]], f$r, TT)
        cnt <- sapply(q, function(z) sum(big > z)); p <- 1 / (TT * 365)
        loss <- sapply(1:3, function(i) {
          (1 - p[i]) * sum(pmax(big - q[i], 0)) + p[i] * (nd * q[i] - sum(pmin(w, q[i])))
        }) / sc / W
        out[[length(out) + 1]] <- data.frame(site = site[j], blk, k, b, m, T = TT, cnt, exp = W / TT,
                                             loss = loss, xi = xi[[m]])
      }
    }
  }
  do.call(rbind, out)
}
