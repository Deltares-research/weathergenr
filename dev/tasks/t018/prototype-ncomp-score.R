# Scores the rules for the number of components against the fixed-count runs of prototype-components.R.
# Usage: Rscript dev/tasks/t018/prototype-ncomp-score.R dev/tasks/t018 <folder with 15x15 files> <runs> [<label>]
# <label>: the label given to prototype-components.R, for example d17; the variant without components is count 0.
#
# Criterion, fixed before the runs were read:
#  error of a count = mean of five absolute errors of the annual rain field, each from the mean over runs:
#    annual variability of the area average, of single cells, and of cells around the area average (percent),
#    driest 3-year mean (percent), and the error over all cell-to-cell correlations (points x 100).
#  best count = smallest error. A count is adequate when the 5 percent bootstrap quantile of
#    (its error - error of the best count) is not above zero; runs are resampled per count.
#  a rule is scored by its regret (error of its count - error of the best count) and by how often its
#    count is adequate, and has to beat the constants 1, 2 and 3.
A <- commandArgs(TRUE); S <- A[1]; DIR <- A[2]; NR <- A[3]; LAB <- if (length(A) > 3) paste0("-", A[4]) else ""
options(width = 200)
ERR <- c("area_sd", "cellsd", "contrast", "dry3", "corr_rmse")
GR <- c(`5x5` = "5", `9x9` = "9", `15x15` = "all"); YR <- c("1981-2025", "1981-2000", "2006-2025")
key <- function(f) substr(sub("weathergenr-climates_", "", sub(".nc", "", f, fixed = TRUE)), 1, 8)
err <- function(x) mean(abs(colMeans(x[, ERR, drop = FALSE])))

# 1. fixed-count runs
runs <- do.call(rbind, lapply(names(GR), function(g) do.call(rbind, lapply(YR, function(y) {
  f <- file.path(S, ".tmp", paste0("annual-", basename(DIR), "-", NR, if (GR[[g]] != "all") paste0("-g", GR[[g]]), "-y", y, LAB, ".rds"))
  r <- readRDS(f); r$grid <- g; r$years <- y; r$k <- ifelse(grepl("pc", r$v), suppressWarnings(as.integer(sub(".*pc", "", r$v))), 0L); r
}))))
set.seed(1)
cases <- split(runs, list(runs$site, runs$grid, runs$years), drop = TRUE)
score <- do.call(rbind, lapply(cases, function(x) {
  by_k <- split(x, x$k); E <- sapply(by_k, err)
  B <- sapply(by_k, function(z) replicate(500, err(z[sample(nrow(z), replace = TRUE), ])))
  best <- names(E)[which.min(E)]
  ok <- apply(B - B[, best], 2, stats::quantile, .05) <= 0
  data.frame(site = x$site[1], grid = x$grid[1], years = x$years[1], k = as.integer(names(E)), E = E,
             regret = E - min(E), best = as.integer(best), adequate = ok, row.names = NULL)
}))

# 2. the rules on the same grid and record
lead <- function(ok) { i <- which(!ok)[1]; if (is.na(i)) length(ok) else i - 1L }
pick <- function(f) {
  x <- suppressMessages(weathergenr::read_netcdf(file.path(DIR, f))); g <- x$grid
  do.call(rbind, lapply(names(GR), function(gs) do.call(rbind, lapply(YR, function(y) {
    yy <- as.integer(strsplit(y, "-")[[1]]); keep <- format(x$date, "%m-%d") != "02-29" & as.integer(format(x$date, "%Y")) %in% yy[1]:yy[2]
    d <- x$data; if (GR[[gs]] != "all") { h <- (as.integer(GR[[gs]]) - 1L) / 2
      d <- d[abs(g$xind - stats::median(unique(g$xind))) <= h & abs(g$yind - stats::median(unique(g$yind))) <= h] }
    AN <- rowsum(sapply(d, function(z) z$precip[keep]), as.integer(format(x$date[keep], "%Y"))) / 365
    v <- stats::prcomp(scale(AN), center = FALSE)$sdev^2; v <- v[seq_len(min(nrow(AN) - 1L, length(v)))]; v <- v / sum(v); r <- length(v)
    cap <- if (nrow(AN) < 25) 2L else 3L
    p <- c(share70 = min(which(cumsum(v) >= .7)[1], max(1L, sum(v >= .05))),
           stick = max(1L, lead(v > rev(cumsum(rev(1 / seq_len(r)))) / r)),
           neff = max(1L, round(1 / sum(v^2))))
    p <- c(p, stats::setNames(pmin(p, cap), paste0(names(p), "_cap")), one = 1L, two = 2L, three = 3L, cap_only = cap)
    data.frame(site = key(f), grid = gs, years = y, rule = names(p), k = pmin(p, 5L), raw = p, neff = 1 / sum(v^2), row.names = NULL)
  }))))
}
picks <- do.call(rbind, lapply(list.files(DIR, pattern = "nc$"), pick))
m <- merge(picks, score[, c("site", "grid", "years", "k", "E", "regret", "adequate", "best")])
m$rec <- ifelse(m$years == "1981-2025", "45 y", "20 y")
saveRDS(list(runs = runs, score = score, picks = m), file.path(S, ".tmp", paste0("ncomp-score", LAB, ".rds")))

# 3. tables
score$rec <- ifelse(score$years == "1981-2025", "45 y", "20 y"); runs$rec <- ifelse(runs$years == "1981-2025", "45 y", "20 y")
ord <- function(x) x[order(match(x$grid, names(GR)), -as.integer(sub(" y", "", x$rec))), ]
cat("\n== Error by fixed count (0 = area average), mean over climates (and windows) ==\n")
print(ord(stats::reshape(stats::aggregate(E ~ k + grid + rec, score, function(z) round(mean(z), 1)), idvar = c("grid", "rec"), timevar = "k", direction = "wide")), row.names = FALSE)
cat("\n== Cases in which each count is best / adequate ==\n")
print(ord(merge(stats::reshape(stats::aggregate(I(k == best) ~ k + grid + rec, score, sum), idvar = c("grid", "rec"), timevar = "k", direction = "wide"),
                stats::reshape(stats::aggregate(adequate ~ k + grid + rec, score, sum), idvar = c("grid", "rec"), timevar = "k", direction = "wide"))), row.names = FALSE)
cat("\n== Statistics by fixed count, mean over climates (standard error) ==\n")
ST <- c("area_sd", "cellsd", "contrast", "corr", "corr_rmse", "sdPC1", "sdPC2", "sdPC3", "sdPC4", "sdPC5", "dry3", "pmean", "dry", "wet", "drymax", "p5day")
for (g in names(GR)) for (rc in c("45 y", "20 y")) { x <- runs[runs$grid == g & runs$rec == rc, ]; cat("\n--", g, rc, "--\n")
  print(noquote(t(sapply(ST, function(s) sapply(split(x, x$k), function(z) { cs <- interaction(z$site, z$years, drop = TRUE)
    mu <- tapply(z[[s]], cs, mean); se <- tapply(z[[s]], cs, function(q) stats::sd(q) / sqrt(length(q))); sprintf("%5.1f (%.1f)", mean(mu), sqrt(sum(se^2)) / length(mu)) }))))) }
cat("\n== Rules: mean count, mean regret, share of cases adequate (percent) ==\n")
sm <- function(x) data.frame(cases = nrow(x), count = round(mean(x$raw), 2), regret = round(mean(x$regret), 2), adequate = round(100 * mean(x$adequate)))
rl <- c("one", "two", "three", "cap_only", "share70", "stick", "neff", "share70_cap", "stick_cap", "neff_cap")
all <- do.call(rbind, lapply(rl, function(r) cbind(rule = r, sm(m[m$rule == r, ])))); cat("\n-- all cases --\n"); print(all, row.names = FALSE)
for (g in names(GR)) for (rc in c("45 y", "20 y")) { cat("\n--", g, rc, "--\n")
  print(do.call(rbind, lapply(rl, function(r) cbind(rule = r, sm(m[m$rule == r & m$grid == g & m$rec == rc, ])))), row.names = FALSE) }
cat("\n== Counts chosen per climate (raw), full record ==\n")
x <- m[m$years == "1981-2025" & m$rule %in% c("share70", "stick", "neff"), ]
print(stats::reshape(x[, c("site", "grid", "rule", "raw")], idvar = c("grid", "rule"), timevar = "site", direction = "wide"), row.names = FALSE)
b <- unique(score[score$years == "1981-2025", c("site", "grid", "best")]); b$rule <- "best"; names(b)[3] <- "raw"
print(stats::reshape(b, idvar = c("grid", "rule"), timevar = "site", direction = "wide"), row.names = FALSE)
