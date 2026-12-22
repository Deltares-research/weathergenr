# Tests for R/evaluate_correlations.R

testthat::test_that("correlations cover every pair of cells and of variables", {
  # Eleven cells, because the text "10" sorts before "2".
  .set_seed_fixed_kind(21)
  dates <- generate_noleap_dates("2001-01-01", 2 * 365)
  mon <- as.integer(format(dates, "%m"))
  cells <- lapply(1:11, function(i) {
    data.frame(id = i, date = dates, mon = mon,
               precip = stats::rexp(length(dates)), temp = mon + stats::rnorm(length(dates)))
  })
  cells[[3]]$temp[5:40] <- NA
  cells[[4]]$precip <- 0
  out <- testthat::expect_no_warning(
    .compute_anomaly_correlations(do.call(rbind, cells), c("precip", "temp")))

  same_variable <- out$variable1 == out$variable2
  testthat::expect_equal(sum(same_variable), 2 * choose(11, 2))
  testthat::expect_equal(sum(!same_variable), 11)
  testthat::expect_true(all((out$id1 == out$id2) != same_variable))
  testthat::expect_false(anyDuplicated(out[c("id1", "variable1", "id2", "variable2")]) > 0)

  anomaly <- function(x) x - stats::ave(x, mon, FUN = function(v) mean(v, na.rm = TRUE))
  value <- function(i, j, a, b) {
    out$value[out$id1 == i & out$id2 == j & out$variable1 == a & out$variable2 == b]
  }
  expected <- function(i, j, a, b) {
    stats::cor(anomaly(cells[[i]][[a]]), anomaly(cells[[j]][[b]]), use = "complete.obs")
  }
  testthat::expect_equal(value(2, 10, "temp", "temp"), expected(2, 10, "temp", "temp"))
  testthat::expect_equal(value(3, 11, "temp", "temp"), expected(3, 11, "temp", "temp"))
  testthat::expect_equal(value(3, 3, "precip", "temp"), expected(3, 3, "precip", "temp"))
  # A cell without precipitation has no correlation.
  testthat::expect_true(is.na(value(4, 4, "precip", "temp")))
  testthat::expect_true(all(is.na(out$value[out$id1 == "4" & out$variable2 == "precip"])))
})

testthat::test_that("conditional correlations split days on precipitation, not on its anomaly", {
  # Half the days are wet in every month, but with very different amounts, so a
  # threshold applied to monthly anomalies would misplace the weak wet days.
  .set_seed_fixed_kind(11)
  dates <- generate_noleap_dates("2001-01-01", 4 * 365)
  mon <- as.integer(format(dates, "%m"))
  wet <- rep_len(c(TRUE, FALSE), length(dates))
  amount <- ifelse(wet, 1.1 + stats::rexp(length(dates), 1 / mon), stats::runif(length(dates)))
  data <- data.frame(id = 1L, mon = mon, date = dates, precip = amount,
                     temp = 20 + mon - 0.5 * log1p(amount) + stats::rnorm(length(dates)))
  thresholds <- data.frame(id = 1L, mon = 1:12, wet.th = 1)
  out <- .compute_conditional_precip_correlations(
    data, c("precip", "temp"), thresholds, wet_def = "monthly_quantile")
  testthat::expect_identical(out$n[match(c("all", "wet", "dry"), out$regime)],
                             c(nrow(data), sum(wet), sum(!wet)))

  within_month <- function(x, m) x - stats::ave(x, m)
  expected <- stats::cor(within_month(log1p(data$precip[wet]), mon[wet]),
                         within_month(data$temp[wet], mon[wet]))
  testthat::expect_equal(unname(out$value[out$regime == "wet"]), expected)

  # Dry days without any rain are constant: no correlation, and no warning.
  data$precip[!wet] <- 0
  out <- testthat::expect_no_warning(.compute_conditional_precip_correlations(
    data, c("precip", "temp"), thresholds, wet_def = "monthly_quantile"))
  testthat::expect_true(is.na(out$value[out$regime == "dry"]))
})
