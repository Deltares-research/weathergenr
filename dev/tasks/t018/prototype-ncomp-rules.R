# Number of components chosen by rules from the literature, by climate, record length and grid size.
# Counts components only; does not run the generator.
# Usage: Rscript dev/tasks/t018/prototype-ncomp-rules.R <out.rds> <folder with 15x15 files> <folder with 2x2 files>
A <- commandArgs(TRUE)
options(width = 200)

annual <- function(p) {
  x <- suppressMessages(weathergenr::read_netcdf(p))
  y <- as.integer(format(x$date, "%Y"))
  M <- sapply(x$data, function(z) tapply(z$precip, y, mean))
  list(M = M, grid = x$grid)
}

std <- function(Z) {
  Z <- Z[, apply(Z, 2, stats::sd) > 0, drop = FALSE]
  scale(Z)
}
evf <- function(Z) {
  d <- svd(std(Z), nu = 0, nv = 0)$d
  d <- d[seq_len(min(nrow(Z) - 1L, length(d)))]
  d^2 / sum(d^2)
}
lead <- function(ok) { i <- which(!ok)[1]; if (is.na(i)) length(ok) else i - 1L }

rules <- function(M, B = 300, kmax = 8) {
  Z <- std(M); n <- nrow(Z); p <- ncol(Z)
  s <- svd(Z); r <- min(n - 1L, p)
  d <- s$d[seq_len(r)]; v <- d^2 / sum(d^2); cv <- cumsum(v)
  kk <- min(kmax, r - 1L)

  # fixed share of variance; Kaiser and Jolliffe's 0.7 version; broken stick
  bs <- rev(cumsum(rev(1 / seq_len(r)))) / r
  # Rule N: each eigenvalue against the same-rank eigenvalue of white noise (95th percentile)
  nul <- replicate(B, evf(matrix(stats::rnorm(n * p), n, p)))
  q95 <- apply(nul, 1, stats::quantile, .95)
  # sequential version: eigenvalue k as a share of what is left, against the largest
  # eigenvalue of white noise with k - 1 fewer dimensions (own approximation of a
  # conditioned test; not Wilks' Tracy-Widom procedure)
  seqN <- 0L
  for (k in seq_len(kk)) {
    stat <- v[k] / sum(v[k:r])
    nn <- n - (k - 1L); pp <- max(p - (k - 1L), 2L)
    nl <- replicate(B, evf(matrix(stats::rnorm(nn * pp), nn, pp))[1])
    if (stat > stats::quantile(nl, .95)) seqN <- k else break
  }
  # North: gap to the next eigenvalue larger than the sampling error
  sep <- (v[-r] - v[-1]) > v[-r] * sqrt(2 / n)
  # Gavish-Donoho hard threshold, noise level unknown
  beta <- min(n, p) / max(n, p)
  om <- 0.56 * beta^3 - 0.95 * beta^2 + 1.82 * beta + 1.43
  # element-wise cross-validation: leave one year out, hide a fifth of the cells,
  # estimate the scores from the other cells, predict the hidden ones
  press <- numeric(kk + 1L)
  grp <- sample(rep_len(1:5, p))
  for (i in seq_len(n)) {
    tr <- M[-i, , drop = FALSE]; keep <- apply(tr, 2, stats::sd) > 0
    mu <- colMeans(tr[, keep, drop = FALSE]); sg <- apply(tr[, keep, drop = FALSE], 2, stats::sd)
    P <- svd(scale(tr[, keep, drop = FALSE]), nu = 0, nv = kk)$v
    xi <- (M[i, keep] - mu) / sg; g <- grp[keep]
    for (h in unique(g)) {
      o <- g == h
      press[1] <- press[1] + sum(xi[o]^2)
      for (k in seq_len(kk)) {
        Pk <- P[!o, seq_len(k), drop = FALSE]
        tk <- tryCatch(solve(crossprod(Pk), crossprod(Pk, xi[!o])), error = function(e) NULL)
        if (is.null(tk)) { press[k + 1L] <- NA; next }
        press[k + 1L] <- press[k + 1L] + sum((xi[o] - P[o, seq_len(k), drop = FALSE] %*% tk)^2)
      }
    }
  }
  # split-half agreement of the space spanned by the first k components (1 = identical)
  ks <- min(6L, (n %/% 2L) - 2L, p)
  sub <- rep(NA_real_, 6); pat <- rep(NA_real_, 6)
  if (ks >= 1) {
    rr <- replicate(60, {
      i <- sample(n, n %/% 2L)
      a <- svd(std(M[i, , drop = FALSE]), nu = 0, nv = ks)$v
      b <- svd(std(M[-i, , drop = FALSE]), nu = 0, nv = ks)$v
      if (nrow(a) != nrow(b)) return(rep(NA_real_, 2 * ks))
      C <- crossprod(a, b)
      c(sapply(seq_len(ks), function(k) sum(C[seq_len(k), seq_len(k)]^2) / k),
        apply(abs(C), 1, max))
    })
    m <- rowMeans(rr, na.rm = TRUE)
    sub[seq_len(ks)] <- m[seq_len(ks)]; pat[seq_len(ks)] <- m[ks + seq_len(ks)]
  }
  c(n = n, p = p, pc1 = 100 * v[1], cum3 = 100 * cv[min(3, r)],
    v70 = which(cv >= .7)[1], v80 = which(cv >= .8)[1], v90 = which(cv >= .9)[1],
    kaiser = sum(v > 1 / p), jolliffe = sum(v > 0.7 / p), stick = lead(v > bs),
    ruleN = lead(v > q95), seqN = seqN,
    north = lead(sep), north_cut = max(c(0L, which(sep[seq_len(kk)]))),
    gd = sum(d > om * stats::median(d)),
    cv = which.min(press) - 1L,
    neff = 1 / sum(v^2),
    sub80 = lead(sub[!is.na(sub)] >= .8), pat80 = lead(pat[!is.na(pat)] >= .8),
    stats::setNames(sub[1:4], paste0("sub", 1:4)))
}

one <- function(p, big) {
  a <- annual(p); M <- a$M; g <- a$grid; site <- sub("_.*", "", sub("weathergenr-climates_", "", sub("\\.nc$", "", basename(p))))
  sets <- if (big) list(`15x15` = rep(TRUE, nrow(g)),
                        `9x9` = g$xind %in% 4:12 & g$yind %in% 4:12,
                        `5x5` = g$xind %in% 6:10 & g$yind %in% 6:10,
                        `3x3` = g$xind %in% 7:9 & g$yind %in% 7:9)
          else list(`2x2` = rep(TRUE, ncol(M)))
  out <- list(); ny <- nrow(M)
  for (gs in names(sets)) for (L in c(ny, 30L, 20L, 15L)) {
    starts <- if (L == ny) 1L else unique(c(seq(1L, ny - L + 1L, by = 5L), ny - L + 1L))
    for (s0 in starts) {
      set.seed(100 + s0)
      r <- tryCatch(rules(M[s0:(s0 + L - 1L), sets[[gs]], drop = FALSE]), error = function(e) NULL)
      if (!is.null(r)) out[[length(out) + 1L]] <- data.frame(site = site, grid = gs, years = L, start = s0, t(r))
    }
  }
  do.call(rbind, out)
}

files <- rbind(data.frame(f = list.files(A[2], "nc$", full.names = TRUE), big = TRUE),
               data.frame(f = list.files(A[3], "nc$", full.names = TRUE), big = FALSE))
cl <- parallel::makeCluster(8)
parallel::clusterExport(cl, c("annual", "std", "evf", "lead", "rules", "one"))
res <- do.call(rbind, parallel::clusterMap(cl, one, files$f, files$big, SIMPLIFY = FALSE))
parallel::stopCluster(cl)
saveRDS(res, A[1])

cols <- c("v70", "v80", "v90", "kaiser", "jolliffe", "stick", "ruleN", "seqN", "north", "north_cut", "gd", "cv", "sub80", "pat80")
cat("\n== Full record, per climate ==\n")
full <- res[res$years == max(res$years), ]
for (gs in unique(full$grid)) {
  cat("\n--", gs, "--\n")
  x <- full[full$grid == gs, c("site", "pc1", "cum3", "neff", cols, paste0("sub", 1:4))]
  x[, c("pc1", "cum3")] <- round(x[, c("pc1", "cum3")]); x$neff <- round(x$neff, 1)
  x[, paste0("sub", 1:4)] <- round(x[, paste0("sub", 1:4)], 2)
  print(x, row.names = FALSE)
}
cat("\n== Median over climates and windows [min-max] ==\n")
agg <- function(z) sprintf("%g [%g-%g]", stats::median(z, na.rm = TRUE), min(z, na.rm = TRUE), max(z, na.rm = TRUE))
tab <- do.call(rbind, lapply(split(res, list(res$grid, res$years), drop = TRUE), function(x)
  data.frame(grid = x$grid[1], years = x$years[1], windows = nrow(x), lapply(x[cols], agg))))
tab <- tab[order(match(tab$grid, c("15x15", "9x9", "5x5", "3x3", "2x2")), -tab$years), ]
print(tab, row.names = FALSE)
cat("\n== Share of short windows that give the full-record answer of the same climate and grid ==\n")
ref <- full[, c("site", "grid", cols)]; names(ref)[-(1:2)] <- paste0(cols, "_ref")
m <- merge(res[res$years < max(res$years), ], ref)
sh <- do.call(rbind, lapply(split(m, list(m$grid, m$years), drop = TRUE), function(x)
  data.frame(grid = x$grid[1], years = x$years[1], lapply(stats::setNames(cols, cols), function(k) round(100 * mean(x[[k]] == x[[paste0(k, "_ref")]], na.rm = TRUE))))))
print(sh[order(match(sh$grid, c("15x15", "9x9", "5x5", "3x3", "2x2")), -sh$years), ], row.names = FALSE)
