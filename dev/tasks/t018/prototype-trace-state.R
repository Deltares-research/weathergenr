# Adds a fourth chain state, days with a trace of rain, to the daily step of commit b502f68.
# States: 0 dry, 1 trace (above the wet threshold, up to TRACE mm), 2 wet, 3 very wet.
# TRACE = 0 leaves state 1 empty and must reproduce the three-state chain; check with
#   Rscript dev/tasks/t018/prototype-trace-state.R check
# Read by prototype-components.R (option s4 with d17). Spell factors are not handled yet.
trace_state_env <- function(TRACE = 1, scores = FALSE) {
  L <- sub("\r$", "", system2("git", c("show", "b502f68:R/resample.R"), stdout = TRUE))
  at <- function(p) { g <- grep(p, L, fixed = TRUE); stopifnot(length(g) == 1); g }
  g <- at("# Markov probabilities, one row per month of the simulation year.")
  L <- append(L, "    PR4 <<- .probs4(obs_precip_sub, match(obs_month_sub, year_month_order), obs_wyear_sub, obs_weight_sub, wet_threshold_by_month_order, extreme_threshold_by_month_order)", g - 1L)
  g <- at("# DAILY LOOP")
  L <- append(L, "    sim_precip_state[year_day0_idx] <- .state4(sim_daily_precip[year_day0_idx], wet_threshold_by_month_order[first_month_order_idx], extreme_threshold_by_month_order[first_month_order_idx])", g - 1L)
  if (scores) L[at("obs_year_rank <- order(abs(obs_annual_precip - sim_annual_precip[y]))[seq_len(k_annual)]")] <- "obs_year_rank <- order(colSums((t(SCORE) - TARGET[y, ])^2))[seq_len(k_annual)]"
  e <- new.env(parent = asNamespace("weathergenr")); e$PR4 <- NULL; e$TRACE <- TRACE
  eval(parse(text = L), e)
  eval(quote({
    .mid <- function(wet, ext) pmax(wet, pmin(TRACE, ext))
    .state4 <- function(p, wet, ext) (p > wet) + (p > .mid(wet, ext)) + (p > ext)
    .probs4 <- function(p, m, yr, w, wet, ext) {
      n <- length(p); s <- .state4(p, wet[m], ext[m]); i <- which(yr[-n] == yr[-1L]); P <- array(0, c(12L, 4L, 4L))
      for (k in 1:12) {
        x <- i[m[i] == k]; a <- if (length(x)) 1 / sqrt(length(x)) else 1
        N <- matrix(0, 4, 4)
        for (from in 0:3) for (to in 0:3) N[from + 1L, to + 1L] <- sum(w[x + 1L][s[x] == from & s[x + 1L] == to])
        N <- N + a * rep(c(1, .mid(wet[k], ext[k]) > wet[k], 1, 1), each = 4)
        P[k, , ] <- N / rowSums(N)
      }
      P
    }
    markov_next_state <- function(state_prev, u_rand, idx, ...) min(findInterval(u_rand, cumsum(PR4[idx, state_prev + 1L, ])), 3L)
    match_transition_positions <- function(state_from, state_to, precip_vec, day0_idx, wet_threshold, extreme_threshold)
      which(.state4(precip_vec[day0_idx], wet_threshold, extreme_threshold) == state_from &
              .state4(precip_vec[day0_idx + 1L], wet_threshold, extreme_threshold) == state_to)
  }), e)
  e
}

if (identical(commandArgs(TRUE), "check")) {
  ref <- new.env(parent = asNamespace("weathergenr")); eval(parse(text = system2("git", c("show", "b502f68:R/resample.R"), stdout = TRUE)), ref)
  for (site in c("bergen", "niamey")) {
    x <- suppressMessages(weathergenr::read_netcdf(file.path("inst/extdata/climates", paste0(site, ".nc"))))
    keep <- format(x$date, "%m-%d") != "02-29"; d <- x$date[keep]; yr <- as.integer(format(d, "%Y")); keep2 <- yr <= 2000
    ap <- rowMeans(sapply(x$data, function(z) z$precip[keep]))[keep2]; at <- rowMeans(sapply(x$data, function(z) z$temp[keep]))[keep2]; d <- d[keep2]; yr <- yr[keep2]
    ann <- as.numeric(tapply(ap, yr, mean)); dd <- data.frame(date = d, month = as.integer(format(d, "%m")), day = as.integer(format(d, "%d")), wyear = yr)
    f <- function(e) e$resample_weather_dates(ann, ann, ap, at, yr[1], length(ann), dd, dd, 1, wet_q = .3, extreme_q = .8, seed = 7L)
    a <- f(ref); z <- f(trace_state_env(0)); t1 <- f(trace_state_env(1))
    cat(site, "- same dates with TRACE 0:", mean(a == z), "- with TRACE 1:", round(mean(a == t1), 3), "\n")
  }
}
