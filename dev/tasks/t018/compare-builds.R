# Compare complete generate_weather() runs of installed builds with the observed record.
# Usage, from the repository root:
#   Rscript dev/tasks/t018/compare-builds.R <build library> <data folder> <grid: all or odd g> <years: all or first-last>
#     <runs> <wet_q> <workers> <result file> [<dry factor>] [<wet factor>] [<climate name pattern>]
# Each job is one climate, run sequentially. Results: one row per climate and realization, simulated against observed
# in percent (correlations in points x 100, weeks copied in percent of days). Summarize with compare-builds-table.R.
A <- commandArgs(TRUE)
LIB <- normalizePath(A[1], "/"); DIR <- A[2]; G <- A[3]; YRS <- A[4]; NR <- as.integer(A[5]); WQ <- as.numeric(A[6])
DF <- if (length(A) > 8) as.numeric(A[9]) else 1; WF <- if (length(A) > 9) as.numeric(A[10]) else 1
files <- list.files(DIR, pattern = "nc$", full.names = TRUE)
if (length(A) > 10) files <- grep(A[11], files, value = TRUE)

job <- function(path) {
  .libPaths(c(LIB, .libPaths())); library(weathergenr, lib.loc = LIB)
  x <- suppressMessages(read_netcdf(path))
  keep <- rep(TRUE, length(x$date))
  if (YRS != "all") { z <- as.integer(strsplit(YRS, "-")[[1]]); keep <- as.integer(format(x$date, "%Y")) %in% z[1]:z[2] }
  g <- x$grid
  cells <- seq_along(x$data)
  if (G != "all") {
    h <- (as.integer(G) - 1) / 2
    cells <- which(abs(g$xind - median(unique(g$xind))) <= h & abs(g$yind - median(unique(g$yind))) <= h)
  }
  data <- lapply(x$data[cells], function(z) z[keep, c("precip", "temp")]); dates <- x$date[keep]; g <- g[cells, ]; g$id <- NULL
  rm(x); gc()
  noleap <- format(dates, "%m-%d") != "02-29"; d <- dates[noleap]
  yr <- as.integer(format(d, "%Y")); mo <- as.integer(format(d, "%m")); ny <- length(unique(yr))
  time <- system.time(out <- suppressWarnings(generate_weather(
    obs_data = data, obs_grid = g, obs_dates = dates, vars = c("precip", "temp"), n_years = ny, start_year = 2001,
    n_realizations = NR, warm_var = "precip", wet_q = WQ, extreme_q = 0.8, seed = 101, save_plots = FALSE,
    dry_spell_factor = rep(DF, 12), wet_spell_factor = rep(WF, 12), out_dir = tempfile("wgr-"))))[["elapsed"]]
  P <- vapply(data, function(z) z$precip[noleap], numeric(length(d)))
  TT <- vapply(data, function(z) z$temp[noleap], numeric(length(d)))
  rm(data); gc()
  s16 <- if (ncol(P) > 16) round(seq(1, ncol(P), length.out = 16)) else seq_len(ncol(P))
  hot <- apply(TT[, s16, drop = FALSE], 2, quantile, 0.95); cold <- apply(TT[, s16, drop = FALSE], 2, quantile, 0.05)
  area <- rowMeans(P)
  state <- area > ave(area, mo, FUN = function(v) quantile(v, WQ))
  AN <- rowsum(P, yr) / 365; m <- colMeans(AN); s <- apply(AN, 2, sd); Z <- sweep(sweep(AN, 2, m), 2, s, "/")
  pc <- svd(Z); np <- min(3, ncol(P)); oc <- cor(AN); up <- upper.tri(oc)
  sy <- rep(seq_len(ny), each = 365)
  stat <- function(ix) {
    p <- P[ix, s16, drop = FALSE]; t <- TT[ix, s16, drop = FALSE]; W <- p > 1; n <- length(ix)
    spell <- function(M, v) mean(unlist(lapply(seq_len(ncol(M)), function(k) { r <- rle(M[, k]); r$lengths[r$values == v] })))
    events <- function(M) mean(apply(M, 2, function(z) { r <- rle(z); sum(r$values & r$lengths >= 3) })) / ny
    lag1 <- function(M) mean(vapply(seq_len(ncol(M)), function(k) cor(M[-1, k], M[-n, k]), 0))
    A2 <- rowsum(P[ix, , drop = FALSE], sy) / 365; Z2 <- sweep(sweep(A2, 2, m), 2, s, "/")
    C2 <- Z2 - rowMeans(Z2); C2 <- sweep(C2, 2, colMeans(C2)); an <- rowMeans(A2)
    pcsd <- apply(Z2 %*% pc$v[, seq_len(np), drop = FALSE], 2, sd); length(pcsd) <- 3
    c(dry = spell(W, FALSE), wet = spell(W, TRUE),
      longdry = mean(vapply(split(seq_len(n), sy), function(i) mean(apply(W[i, , drop = FALSE], 2, function(z) { r <- rle(z); max(c(0, r$lengths[!r$values])) })), 0)),
      area_dry = spell(cbind(state[ix]), FALSE), area_wet = spell(cbind(state[ix]), TRUE),
      rain = mean(p), wetdays = mean(W), p5day = mean(tapply(as.numeric(stats::filter(area[ix], rep(1, 5))), sy, max, na.rm = TRUE)),
      rainlag = lag1(p), templag = lag1(t), heat = events(t(t(t) > hot)), cold = events(t(t(t) < cold)),
      area_sd = sd(an), contrast = sqrt(mean(C2^2)), sdPC1 = pcsd[1], sdPC2 = pcsd[2], sdPC3 = pcsd[3],
      dry3 = min(stats::filter(an, rep(1 / 3, 3)), na.rm = TRUE), wet3 = max(stats::filter(an, rep(1 / 3, 3)), na.rm = TRUE),
      corr = mean(cor(A2)[up]), corr_rmse = sqrt(mean((cor(A2)[up] - oc[up])^2)),
      week = mean(stats::filter(as.numeric(c(0, diff(ix)) == 1), rep(1, 6), sides = 1) == 6, na.rm = TRUE),
      repeats = mean(diff(ix) == 0))
  }
  o <- stat(seq_along(d))
  z <- vapply(out$resampled, function(v) stat(match(v, d)), o)
  points <- c("corr", "corr_rmse", "week", "repeats"); ratio <- setdiff(names(o), points)
  z[ratio, ] <- 100 * (z[ratio, ] / o[ratio] - 1); z["corr", ] <- z["corr", ] - o["corr"]; z[points, ] <- 100 * z[points, ]
  data.frame(climate = sub("weathergenr-climates_", "", sub("_.*|\\.nc$", "", sub("weathergenr-climates_", "", basename(path)))),
             run = seq_len(NR), seconds = time, t(z), row.names = NULL)
}
cl <- parallel::makeCluster(min(as.integer(A[7]), length(files)))
parallel::clusterExport(cl, c("LIB", "YRS", "G", "NR", "WQ", "DF", "WF"))
res <- do.call(rbind, parallel::parLapplyLB(cl, files, job, chunk.size = 1)); parallel::stopCluster(cl)
stopifnot(length(unique(res$climate)) == length(files))
saveRDS(res, A[8]); cat("saved", A[8], "| mean seconds per climate", round(mean(tapply(res$seconds, res$climate, mean)), 1), "\n")
