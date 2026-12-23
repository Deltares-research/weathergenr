# Time and memory of the parts of the proposed step, for the design's section on computation. Not the prototype.
# Usage, from the repository root: Rscript dev/tasks/t006/cost-estimate.R <folder with the 15x15 climates>
suppressMessages(library(weathergenr)); source("dev/tasks/t006/tail-test/fit.R"); set.seed(1)
dir <- commandArgs(TRUE)[1]; sec <- function(e) system.time(e)[["elapsed"]]; k <- 3
cat(R.version.string, "|", basename(extSoftVersion()[["BLAS"]]), "| cores", parallel::detectCores(), "\n")
files <- list.files(dir, "15x15.nc$", full.names = TRUE)
cat("\nDays per year with at least one heavy cell, and heavy cells on such a day (225 cells)\n")
for (f in files) {
  o <- read_netcdf(f, keep_leap_day = FALSE, verbose = FALSE)
  P <- vapply(o$data, function(d) d$precip, numeric(length(o$date))); n <- nrow(P) / 365
  u <- apply(P, 2, function(x) sort(x, decreasing = TRUE)[k * n + 1]); H <- sweep(P, 2, u) > 0; h <- rowSums(H)
  cat(sprintf("%-45s %.0f days, mean %.0f cells\n", basename(f), sum(h > 0) / n, mean(h[h > 0])))
  if (grepl("seville", f)) keep <- list(P = P, u = u, H = H, n = n, o = o)
}
P <- keep$P; u <- keep$u; H <- keep$H; n <- keep$n; J <- ncol(P); D <- which(rowSums(H) > 0)
cat("\nSeville, 225 cells, 45 years\n")
cat("tail fit, all cells:", sec(F <- lapply(1:J, function(j) prof(P[H[, j], j] - u[j]))), "s\n")
cat("rank correlation of all days:", sec(R <- 2 * sin(pi / 6 * cor(P, method = "spearman"))), "s\n")
Z <- matrix(NA, nrow(P), J)
for (j in 1:J) {i <- H[, j]; Z[i, j] <- qnorm((rank(P[i, j], ties.method = "first") - .5) / sum(i))}
cat("correlation of heavy scores, all pairs:", sec(suppressWarnings(C <- cor(Z, use = "pairwise.complete.obs"))), "s\n")
root <- function(R) {e <- eigen(R, symmetric = TRUE); L <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow(R)); L / sqrt(rowSums(L^2))}
cat("matrix root:", sec(L <- root(R)), "s\n")
step <- function(L, d, J) {f <- matrix(rnorm(d * J), d) %*% t(L); e <- matrix(rnorm(d * J), d) %*% t(L)
  z <- .9 * qnorm((sample(135, d * J, TRUE) - 1 + pnorm(f)) / 135) + sqrt(.19) * e; 10 / .114 * (pnorm(z, lower.tail = FALSE)^-.114 - 1)}
cat("noise and new amounts, one realization of 45 years,", length(D), "days:", sec(for (i in 1:5) step(L, length(D), J)) / 5, "s\n")
cat("\nScaling with the number of cells (matrix root; one realization of 45 years with 5000 changed days)\n")
for (m in c(225, 500, 1000, 2000)) {
  x <- cbind(runif(m), runif(m)); R <- exp(-as.matrix(dist(x)) / .5); a <- sec(L <- root(R))
  cat(sprintf("%5d cells: matrix %.0f MB, root %.1f s, realization %.1f s\n", m, m^2 * 8 / 2^20, a, sec(step(L, 5000, m))))
}
cat("\nGenerator without the step, Seville, 45 years, 5 realizations, sequential\n")
o <- keep$o; for (m in c(4, 225)) {
  i <- if (m == 4) c(112, 113, 127, 128) else 1:225; g <- o$grid[i, ]; g$id <- seq_along(i)
  t <- sec(suppressMessages(suppressWarnings(generate_weather(o$data[i], g, o$date, vars = c("precip", "temp"), n_years = 45,
    n_realizations = 5, seed = 1, save_plots = FALSE, verbose = FALSE, out_dir = tempfile()))))
  cat(m, "cells:", round(t, 1), "s\n")
}
cat("daily values of one realization, 4 variables, 225 cells, 45 years:", round(45 * 365 * 225 * 4 * 8 / 2^20), "MB\n")
