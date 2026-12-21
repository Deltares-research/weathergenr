# Prototype for t014: an ensemble check and a realization profile to replace
# the fit score and rank. Uses the saved Ntoum run and no package code.
#
# Run from the repository root:
#   Rscript dev/tasks/t014/prototype.R
#
# Input:  dev/tasks/t014/.tmp/ntoum-run.rds (untracked). It holds the observed
#         ERA5 data, the resampled dates of 11 realizations and a few values
#         saved by evaluate_weather_generator() for cross-checking.
# Output: dev/tasks/t014/prototype-tables.md

dir <- "dev/tasks/t014"
run <- readRDS(file.path(dir, ".tmp", "ntoum-run.rds"))
wet_limit <- 1          # mm/day, the package default
very_wet_q <- 0.95      # quantile of a cell's observed wet days
n_boot <- 2000

# ---- Observed and simulated daily series -----------------------------------
# One matrix per variable, days in rows and grid cells in columns. Simulated
# days are observed days looked up by date.
all_dates <- run$obs$date
as_matrix <- function(v, rows) vapply(run$obs$data, function(d) d[[v]][rows], numeric(length(rows)))
yr <- as.integer(format(all_dates, "%Y"))
keep <- which(yr >= run$config$obs_period[1] & yr <= run$config$obs_period[2] &
                format(all_dates, "%m-%d") != "02-29")
series <- function(rows, dates) {
  list(P = as_matrix("precip", rows), T = as_matrix("temp", rows), TX = as_matrix("temp_max", rows),
       year = as.integer(factor(as.integer(format(dates, "%Y")))),
       mon = as.integer(format(dates, "%m")))
}
obs <- series(keep, all_dates[keep])
sims <- lapply(run$resampled, function(d) {
  rows <- match(d, all_dates)
  stopifnot(!anyNA(rows), all(rows %in% keep))
  series(rows, run$sim_dates)
})
n_years <- max(obs$year)
stopifnot(all(vapply(sims, function(s) max(s$year), 1L) == n_years),
          all(table(obs$year) == 365))

# ---- Cross-check against values the package saved --------------------------
chk <- run$check
near <- function(a, b) isTRUE(all.equal(a, b, tolerance = 1e-6))
dm <- chk$daily_mean[chk$daily_mean$mon == 1 & chk$daily_mean$variable == "precip" &
                       chk$daily_mean$stat == "mean", ]
ap <- chk$annual_precip
stopifnot(
  near(mean(sims[[1]]$P[sims[[1]]$mon == 1, 1]), dm$Simulated),
  near(mean(obs$P[obs$mon == 1, 1]), dm$Observed),
  near(mean(rowMeans(obs$P)[obs$year == 1]),
       ap$obs$Observed[ap$obs$year == 1 & ap$obs$variable == "precip" & ap$obs$stat == "mean"]),
  near(mean(rowMeans(sims[[1]]$P)[sims[[1]]$year == 1]),
       ap$sim$Simulated[ap$sim$rlz == "1" & ap$sim$year == 1 & ap$sim$variable == "precip" &
                          ap$sim$stat == "mean"])
)
# Wet days, very wet days and mean spell lengths of January in grid cell 1.
saved <- function(d, stat, type, col) d[[col]][d$mon %in% 1 & d$stat == stat & d$type == type]
jan_spell <- function(s, wet) {
  r <- rle(s$P[, 1] > wet_limit)
  start <- cumsum(c(1, utils::head(r$lengths, -1)))
  inner <- seq_along(r$lengths) > 1 & seq_along(r$lengths) < length(r$lengths)
  mean(r$lengths[inner & r$values == wet & s$mon[start] == 1])
}
jan_days <- function(s, limit) sum(s$P[s$mon == 1, 1] > limit) / max(s$year)
very_wet_1 <- stats::quantile(obs$P[obs$P[, 1] > wet_limit, 1], very_wet_q)
checks <- c(
  wet_days_obs = near(jan_days(obs, wet_limit), saved(chk$wetdry, "Wet", "days", "Observed")),
  wet_days_sim = near(jan_days(sims[[1]], wet_limit), saved(chk$wetdry, "Wet", "days", "Simulated")),
  very_wet_obs = near(jan_days(obs, very_wet_1), saved(chk$wetdry, "Very wet", "days", "Observed")),
  very_wet_sim = near(jan_days(sims[[1]], very_wet_1), saved(chk$wetdry, "Very wet", "days", "Simulated")),
  dry_spell_obs = near(jan_spell(obs, FALSE), saved(chk$spells, "Dry", "spells", "Observed")[1]),
  wet_spell_obs = near(jan_spell(obs, TRUE), saved(chk$spells, "Wet", "spells", "Observed")[1]),
  wet_spell_sim = near(jan_spell(sims[[1]], TRUE), saved(chk$spells, "Wet", "spells", "Simulated")[1]))
stopifnot(checks)

# ---- Statistics of one series ----------------------------------------------
very_wet_limit <- apply(obs$P, 2, function(p) stats::quantile(p[p > wet_limit], very_wet_q))
roll_mean <- function(x, k) if (k == 1) x else as.numeric(stats::filter(x, rep(1 / k, k), sides = 1))[-seq_len(k - 1)]
# As in the package, the first and last spell of a series are cut off by the
# ends of the record and do not count.
spells <- function(p) {
  r <- rle(p > wet_limit)
  r <- lapply(r, function(x) x[-c(1, length(x))])
  c(dry_mean = mean(r$lengths[!r$values]), wet_mean = mean(r$lengths[r$values]),
    dry_max = max(r$lengths[!r$values]), wet_max = max(r$lengths[r$values]))
}
annual <- function(s) {
  list(precip = as.numeric(tapply(rowMeans(s$P), s$year, sum)),
       temp = as.numeric(tapply(rowMeans(s$T), s$year, mean)),
       wet = as.numeric(tapply(rowMeans(s$P > wet_limit), s$year, sum)))
}
detrended_sd <- function(x) stats::sd(stats::residuals(stats::lm(x ~ seq_along(x))))
moments <- function(a) {
  c(precip_mean = mean(a$precip), precip_sd = stats::sd(a$precip),
    temp_mean = mean(a$temp), temp_sd = stats::sd(a$temp), wet_days = mean(a$wet))
}
describe <- function(s) {
  a <- annual(s)
  sp <- rowMeans(apply(s$P, 2, spells))
  multi <- unlist(lapply(c(1, 3, 5), function(k) {
    m <- roll_mean(a$precip, k)
    stats::setNames(c(min(m), max(m)), paste0(c("driest_", "wettest_"), k))
  }))
  c(moments(a),
    precip_lag1 = stats::cor(a$precip[-1], a$precip[-n_years]),
    temp_sd_detrended = detrended_sd(a$temp),
    very_wet_days = mean(colSums(sweep(s$P, 2, very_wet_limit, ">"))) / n_years,
    dry_spell_mean = sp[["dry_mean"]], wet_spell_mean = sp[["wet_mean"]],
    multi, dry_spell_max = sp[["dry_max"]], wet_spell_max = sp[["wet_max"]])
}
o <- describe(obs)
S <- vapply(sims, describe, o)   # statistics in rows, realizations in columns
n_rlz <- ncol(S)

# ---- Sampling range of the record ------------------------------------------
# Years drawn with replacement. Valid only for statistics that do not depend on
# the order of years, and it ignores year-to-year persistence.
set.seed(1)
a_obs <- annual(obs)
boot <- replicate(n_boot, moments(lapply(a_obs, `[`, sample.int(n_years, replace = TRUE))))
boot_range <- apply(boot, 1, stats::quantile, c(0.025, 0.975))

# ---- Table 1: ensemble check -----------------------------------------------
labels <- c(
  precip_mean = "Annual precipitation, mean (mm)", precip_sd = "Annual precipitation, SD (mm)",
  precip_lag1 = "Annual precipitation, lag-1 correlation",
  temp_mean = "Annual temperature, mean (°C)", temp_sd = "Annual temperature, SD (°C)",
  temp_sd_detrended = "Annual temperature, SD without the linear trend (°C)",
  wet_days = "Wet days per year", very_wet_days = "Very wet days per year",
  dry_spell_mean = "Mean dry spell (days)", wet_spell_mean = "Mean wet spell (days)",
  driest_1 = "Driest year (mm)", driest_3 = "Driest 3-year mean (mm)", driest_5 = "Driest 5-year mean (mm)",
  wettest_1 = "Wettest year (mm)", wettest_3 = "Wettest 3-year mean (mm)", wettest_5 = "Wettest 5-year mean (mm)",
  dry_spell_max = "Longest dry spell (days)", wet_spell_max = "Longest wet spell (days)")
# Whether the annual-trace filter (filter_warm_pool) selects on the statistic.
in_filter <- c(precip_mean = "yes", precip_sd = "yes", precip_lag1 = "indirect",
               driest_1 = "indirect", wettest_1 = "indirect")
digits <- c(precip_lag1 = 2, temp_mean = 2, temp_sd = 3, temp_sd_detrended = 3, very_wet_days = 1,
            dry_spell_mean = 2, wet_spell_mean = 2, dry_spell_max = 1, wet_spell_max = 0)
fmt <- function(x, k) formatC(x, format = "f", digits = if (k %in% names(digits)) digits[[k]] else 0, big.mark = ",")
keys <- names(labels)
t1 <- data.frame(
  Statistic = unname(labels),
  Observed = mapply(fmt, o[keys], keys),
  Median = mapply(fmt, apply(S[keys, ], 1, stats::median), keys),
  Range = paste(mapply(fmt, apply(S[keys, ], 1, min), keys), "to", mapply(fmt, apply(S[keys, ], 1, max), keys)),
  Above = paste(rowSums(S[keys, ] > o[keys]), "of", n_rlz),
  Filter = ifelse(keys %in% names(in_filter), in_filter[keys], "no"))
names(t1) <- c("Statistic", "Observed", "Median of realizations", "Range of realizations",
               "Realizations above observed", "Selected on in the annual model")

# Monthly statistics: in how many months the observed value is inside the range.
monthly <- function(s) {
  c(tapply(rowMeans(s$P), s$mon, mean), tapply(rowMeans(s$T), s$mon, mean),
    tapply(rowMeans(s$P > wet_limit), s$mon, sum) / n_years)
}
mo <- monthly(obs); MS <- vapply(sims, monthly, mo)
inside <- mo >= apply(MS, 1, min) & mo <= apply(MS, 1, max)
grp <- rep(c("Monthly mean precipitation", "Monthly mean temperature", "Wet days per month"), each = 12)
t1b <- data.frame(Statistic = unique(grp),
                  Inside = paste(tapply(inside, factor(grp, unique(grp)), sum), "of 12"))
names(t1b)[2] <- "Months with observed inside range"

# ---- Table 4: candidate statistics from Najibi et al. (2024) ---------------
# Their Tables 1 and 2, less what tables 1 to 3 and the package figures already
# cover. Fixed temperature limits (32.2 and -7 degrees C) are replaced by the
# 95th percentile of each cell's observed daily maximum.
heavy_limit <- apply(obs$P, 2, function(p) stats::quantile(p[p > wet_limit], 0.99))
hot_limit <- apply(obs$TX, 2, stats::quantile, 0.95)
heat_waves <- function(tx, limit) {
  r <- rle(tx > limit)
  r$lengths[r$values & r$lengths >= 3]
}
candidates <- function(s) {
  a <- annual(s)$precip
  cells <- vapply(seq_len(ncol(s$P)), function(j) {
    p <- s$P[, j]
    five <- as.numeric(stats::filter(p, rep(1, 5), sides = 1))
    w <- heat_waves(s$TX[, j], hot_limit[j])
    c(daily_sd = stats::sd(p), max_1 = mean(tapply(p, s$year, max)), max_1_record = max(p),
      max_5 = mean(tapply(five, s$year, max, na.rm = TRUE)), heavy_days = sum(p >= heavy_limit[j]) / n_years,
      heat_n = length(w) / n_years, heat_mean = mean(w), heat_max = max(w))
  }, numeric(8))
  c(rowMeans(cells), driest_2 = min(roll_mean(a, 2)), driest_10 = min(roll_mean(a, 10)),
    wettest_10 = max(roll_mean(a, 10)))
}
labels4 <- c(
  daily_sd = "Daily precipitation, SD (mm)", max_1 = "Wettest day of the year, mean (mm)",
  max_1_record = "Wettest day of the record (mm)", max_5 = "Wettest 5 days of the year, mean (mm)",
  heavy_days = "Heavy days per year (above the 99th percentile of wet days)",
  driest_2 = "Driest 2-year mean (mm)", driest_10 = "Driest 10-year mean (mm)",
  wettest_10 = "Wettest 10-year mean (mm)",
  heat_n = "Heat waves per year (3 or more hot days in a row)",
  heat_mean = "Heat wave length, mean (days)", heat_max = "Heat wave length, longest (days)")
digits <- c(digits, daily_sd = 2, max_1 = 1, max_1_record = 1, max_5 = 1, heavy_days = 2,
            heat_n = 2, heat_mean = 2, heat_max = 1)
o4 <- candidates(obs); S4 <- vapply(sims, candidates, o4); k4 <- names(labels4)
t4 <- data.frame(
  Statistic = unname(labels4),
  Observed = mapply(fmt, o4[k4], k4),
  Median = mapply(fmt, apply(S4[k4, ], 1, stats::median), k4),
  Range = paste(mapply(fmt, apply(S4[k4, ], 1, min), k4), "to", mapply(fmt, apply(S4[k4, ], 1, max), k4)),
  Above = paste(rowSums(S4[k4, ] > o4[k4]), "of", n_rlz))
names(t4) <- c("Statistic", "Observed", "Median of realizations", "Range of realizations",
               "Realizations above observed")
# Spread of monthly totals across years: 10th and 90th percentile in each month.
month_spread <- function(s) {
  m <- tapply(rowMeans(s$P), list(s$year, s$mon), sum)
  c(apply(m, 2, stats::quantile, 0.1), apply(m, 2, stats::quantile, 0.9))
}
ms <- month_spread(obs); MSS <- vapply(sims, month_spread, ms)
grp4 <- rep(c("Monthly precipitation, 10th percentile across years",
              "Monthly precipitation, 90th percentile across years"), each = 12)
t4b <- data.frame(Statistic = unique(grp4),
                  Inside = paste(tapply(ms >= apply(MSS, 1, min) & ms <= apply(MSS, 1, max),
                                        factor(grp4, unique(grp4)), sum), "of 12"),
                  Above = paste(tapply(rowSums(MSS > ms) > n_rlz / 2, factor(grp4, unique(grp4)), sum), "of 12"))
names(t4b)[2:3] <- c("Months with observed inside range", "Months where most realizations are above observed")

# ---- Table 2: realization profile ------------------------------------------
pct <- function(k) sprintf("%+.1f", 100 * (S[k, ] / o[[k]] - 1))
dif <- function(k) sprintf("%+.0f", round(S[k, ] - o[[k]]) + 0)
old_rank <- run$fit_summary$rank[match(sub("rlz_", "", colnames(S)), run$fit_summary$rlz)]
t2 <- data.frame(
  Realization = sub("rlz_", "", colnames(S)), `Old rank` = old_rank,
  `Mean (%)` = pct("precip_mean"), `SD (%)` = pct("precip_sd"),
  `Driest year (%)` = pct("driest_1"), `Driest 3 yr (%)` = pct("driest_3"), `Driest 5 yr (%)` = pct("driest_5"),
  `Wettest year (%)` = pct("wettest_1"), `Wettest 3 yr (%)` = pct("wettest_3"), `Wettest 5 yr (%)` = pct("wettest_5"),
  `Longest dry spell (days)` = dif("dry_spell_max"), `Longest wet spell (days)` = dif("wet_spell_max"),
  check.names = FALSE)

# ---- Table 3: spread of realizations against the record's sampling range ---
bk <- rownames(boot)
t3 <- data.frame(
  Statistic = unname(labels[bk]),
  Observed = mapply(fmt, o[bk], bk),
  Sampling = paste(mapply(fmt, boot_range[1, bk], bk), "to", mapply(fmt, boot_range[2, bk], bk)),
  Range = paste(mapply(fmt, apply(S[bk, ], 1, min), bk), "to", mapply(fmt, apply(S[bk, ], 1, max), bk)),
  Share = ifelse(apply(S[bk, ], 1, max) < boot_range[1, bk] | apply(S[bk, ], 1, min) > boot_range[2, bk],
                 "no overlap",
                 sprintf("%.0f %%", 100 * (apply(S[bk, ], 1, max) - apply(S[bk, ], 1, min)) /
                           (boot_range[2, bk] - boot_range[1, bk]))))

# The annual traces the realizations were resampled to follow.
w <- run$warm
rel <- function(x, ref) sprintf("%+.1f to %+.1f %%", 100 * (min(x) / ref - 1), 100 * (max(x) / ref - 1))
ann_sim <- vapply(sims, function(s) annual(s)$precip, numeric(n_years)) / 365
stage <- c(
  sprintf("- Selected annual traces: mean %s, SD %s of the record.",
          rel(colMeans(w$sim), mean(w$obs)), rel(apply(w$sim, 2, stats::sd), stats::sd(w$obs))),
  sprintf("- Delivered daily series: mean %s, SD %s of the record.",
          rel(S["precip_mean", ], o[["precip_mean"]]), rel(S["precip_sd", ], o[["precip_sd"]])),
  sprintf("- Correlation between a realization's annual precipitation and its annual trace: %.2f to %.2f.",
          min(diag(stats::cor(ann_sim, w$sim))), max(diag(stats::cor(ann_sim, w$sim)))))
names(t3) <- c("Statistic", "Observed", "Sampling range of the record (95 %)",
               "Range of realizations", "Realization range as share of sampling range")

# ---- Write -----------------------------------------------------------------
md <- function(d) {
  c(paste0("| ", paste(names(d), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(d)), collapse = "|"), "|"),
    apply(d, 1, function(r) paste0("| ", paste(trimws(r), collapse = " | "), " |")))
}
out <- c(
  "# t014 prototype tables", "",
  sprintf("Ntoum, ERA5, %d observed years (%d to %d) against %d realizations of %d years. Written by `prototype.R`; do not edit.",
          n_years, run$config$obs_period[1], run$config$obs_period[2], n_rlz, n_years), "",
  "Precipitation and temperature are averaged over the 6 grid cells before annual statistics are taken. Wet days, very wet days and spells are counted in each grid cell and then averaged. A day is wet above 1 mm; a very wet day exceeds the 95th percentile of the cell's observed wet days. Multi-year means are the lowest and highest means over consecutive years. The longest spell is the longest of the whole record in each cell, not the longest of each year as in the package's figure; as in the package, the spells cut off by the two ends of a record are left out.", "",
  "With 11 realizations, an observed value falls outside their range about one time in six by chance, so 0 of 11 or 11 of 11 on a single row is weak evidence on its own.", "",
  "## 1. Ensemble check", "", md(t1), "", md(t1b), "",
  "## 2. Realization profile", "",
  "Differences from the observed record: annual precipitation statistics in percent, spells in days.", "", md(t2), "",
  "## 3. Spread of the realizations against the sampling range of the record", "",
  sprintf("The sampling range comes from %d resamples of the %d observed years with replacement. It ignores persistence between years.", n_boot, n_years), "",
  md(t3), "",
  "Annual precipitation at the two stages of the generator:", "", stage, "",
  "## 4. Candidate statistics from Najibi et al. (2024)", "",
  "Daily statistics are taken in each grid cell and averaged. A hot day has a daily maximum above the 95th percentile of the cell's observed daily maxima; the paper's fixed limits of 32.2 and -7 °C do not suit this climate. The observed temperature keeps its trend here.", "",
  md(t4), "", md(t4b))
writeLines(enc2utf8(out), file.path(dir, "prototype-tables.md"), useBytes = TRUE)
cat(out, sep = "\n")
