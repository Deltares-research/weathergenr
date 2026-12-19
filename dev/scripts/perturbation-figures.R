# Journal figures of the perturbed climate, drawn from a stochastic ensemble.
#
# Run from the repository root:
#   Rscript dev/scripts/perturbation-figures.R         # full: 20 realizations x 30 years
#   Rscript dev/scripts/perturbation-figures.R smoke   # smoke: 4 realizations x 16 years
#
# Writes to output/perturbation-journal-figures/ (smoke: its smoke/ subdirectory):
# six figures as PNG, PDF and CSV, captions.md, checks.md, run-info.txt,
# wet-day-fractions.csv, phase0-variance.csv and phase0-summary.csv. cache/ holds
# the generated ensemble and per-scenario summaries. A cached ensemble is reused
# while its generator settings equal `config`; a scenario summary is reused while
# its settings, SUMMARY_VERSION and the perturbation source files are unchanged.
# Deleting cache/ forces a full rerun. Board task t004; its brief.md holds the
# figure specification.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

# Settings ----------------------------------------------------------------------

make_config <- function(mode) {
  full <- identical(mode, "full")
  out_dir <- file.path("output", "perturbation-journal-figures")
  # Scenario summaries go stale when the perturbation code changes.
  source_files <- c("R/quantile_mapping.R", "R/climate_perturbations.R")
  list(
    mode = mode,
    out_dir = if (full) out_dir else file.path(out_dir, "smoke"),
    generator = list(
      vars = c("precip", "temp", "temp_min", "temp_max"),
      n_years = if (full) 30L else 16L,
      start_year = 2030L,
      year_start_month = 1L,
      n_realizations = if (full) 20L else 4L,
      warm_var = "precip",
      warm_pool_size = 100L,
      warm_signif = 0.80,
      wet_q = 0.20,
      extreme_q = 0.80,
      seed = 100L
    ),
    perturb_seed = 42L,
    source = tools::md5sum(source_files),
    # Two wet-day definitions, deliberately kept apart: statistics use >= 1 mm,
    # while the quantile mapping treats any day > 0 mm as wet (package default
    # `precip_intensity_threshold = 0`, which this script leaves unset).
    stat_wet_mm = 1,
    qm_wet_mm = 0,
    cell = 1L,
    prob_grid = c(seq(0.5, 0.9, by = 0.02), seq(0.91, 0.99, by = 0.01),
                  seq(0.991, 0.999, by = 0.001)),
    grid_delta = 0:5,
    grid_factor = round(seq(0.7, 1.3, by = 0.1), 2),
    grid_range = c(0.9, 1, 1.1)
  )
}

factor_id <- function(f) sprintf("P%.2f", f)
temp_id <- function(delta, range) sprintf("T%d_r%.2f", as.integer(delta), range)

scenario_specs <- function(cfg) {
  rep12 <- function(x) rep(x, 12)
  step <- list(temp_transient = FALSE, precip_transient = FALSE)
  ramp <- list(temp_transient = TRUE, precip_transient = TRUE)
  s1 <- list(temp_delta = rep12(2), precip_mean_factor = rep12(0.85))
  s2 <- list(temp_delta = rep12(4), precip_mean_factor = rep12(1.15))
  no_warming <- list(temp_delta = rep12(0))
  args <- list(
    S1_step = c(s1, step),
    S2_step = c(s2, step),
    S1_trans = c(s1, ramp),
    S2_trans = c(s2, ramp),
    M1 = c(no_warming, list(precip_mean_factor = rep12(1.15)), step),
    M2 = c(no_warming, list(precip_mean_factor = rep12(1), precip_var_factor = rep12(1.5),
                            scale_var_with_mean = FALSE), step),
    M3 = c(no_warming, list(precip_mean_factor = rep12(1.15), exaggerate_extremes = TRUE,
                            extreme_prob_threshold = 0.95, extreme_k = 1.2), step)
  )
  for (f in cfg$grid_factor) {
    args[[factor_id(f)]] <- c(no_warming, list(precip_mean_factor = rep12(f)), step)
  }
  specs <- lapply(args, function(a) list(args = a, temp_only = FALSE))
  # The figure-6 grid is separable: the precipitation mapping reads only
  # precipitation, and temperature and PET read only temperature. So the
  # precipitation axis runs above with no warming, and the temperature axis runs
  # here with precipitation zeroed, which skips the quantile mapping. A full call
  # at one node checks that the two halves reproduce it exactly.
  for (d in cfg$grid_delta) {
    for (r in cfg$grid_range) {
      range_arg <- if (r == 1) list() else list(temp_range_factor = rep12(r))
      specs[[temp_id(d, r)]] <- list(
        args = c(list(temp_delta = rep12(d), precip_mean_factor = rep12(1)), range_arg, step),
        temp_only = TRUE
      )
    }
  }
  specs
}

# Ensemble and scenarios ----------------------------------------------------------

load_ensemble <- function(cfg) {
  path <- file.path(cfg$out_dir, "cache", "ensemble.rds")
  key <- cfg$generator
  if (file.exists(path)) {
    cached <- readRDS(path)
    if (identical(cached$key, key)) {
      message("Reusing cached ensemble: ", path)
      return(cached)
    }
    message("Cached ensemble settings differ from config; regenerating.")
  }
  g <- cfg$generator
  fixture <- system.file("extdata", "ntoum_era5_data.nc", package = "weathergenr")
  obs <- weathergenr::read_netcdf(nc_path = fixture, var = g$vars, verbose = FALSE)
  gen <- do.call(weathergenr::generate_weather, c(
    list(obs_data = obs$data, obs_grid = obs$grid, obs_dates = obs$date,
         out_dir = file.path(cfg$out_dir, "cache", "generation"),
         save_plots = FALSE, verbose = TRUE),
    g
  ))
  prepared <- weathergenr::prepare_evaluation_data(
    gen_output = gen, obs_data = obs$data, obs_dates = obs$date,
    grid_ids = obs$grid$id, variables = g$vars,
    year_start_month = g$year_start_month, verbose = FALSE
  )
  # Provenance only: the key holds settings, not the generator code that used them.
  ensemble <- list(
    key = key,
    generated_with = sprintf("weathergenr %s at %s", utils::packageVersion("weathergenr"),
                             git_output("rev-parse", "--short", "HEAD")[1]),
    dates = gen$dates,
    grid = as.data.frame(obs$grid),
    sim = lapply(prepared$sim_data, function(rlz) {
      lapply(rlz, function(cell) cell[g$vars])
    }),
    obs = list(data = lapply(obs$data, as.data.frame), date = obs$date)
  )
  saveRDS(ensemble, path)
  ensemble
}

perturb_realization <- function(base, spec, ens, cfg, diagnostic = FALSE) {
  input <- base
  if (spec$temp_only) {
    input <- lapply(base, function(cell) {
      cell$precip <- 0 * cell$precip
      cell
    })
  }
  result <- do.call(weathergenr::apply_climate_perturbations, c(
    list(data = input, grid = ens$grid, date = ens$dates,
         seed = cfg$perturb_seed, diagnostic = diagnostic),
    spec$args
  ))
  cells <- if (diagnostic) result$data else result
  if (spec$temp_only) {
    for (i in seq_along(cells)) cells[[i]]$precip <- base[[i]]$precip
  }
  list(cells = cells, qm = if (diagnostic) result$diagnostic else NULL)
}

# Bump when summarize_run() changes what it stores, so cached summaries refresh.
SUMMARY_VERSION <- 3L

run_scenario <- function(id, spec, ens, cfg, keep_detail = FALSE) {
  path <- file.path(cfg$out_dir, "cache", paste0("scenario-", id, ".rds"))
  key <- list(version = SUMMARY_VERSION, ensemble = ens$key, spec = spec, seed = cfg$perturb_seed,
              prob_grid = cfg$prob_grid, stat_wet = cfg$stat_wet_mm,
              qm_wet = cfg$qm_wet_mm, keep_detail = keep_detail, source = cfg$source)
  if (file.exists(path)) {
    cached <- readRDS(path)
    if (identical(cached$key, key)) {
      return(cached$value)
    }
  }
  message(format(Sys.time(), "%H:%M:%S"), "  scenario ", id)
  n_rlz <- length(ens$sim)
  value <- vector("list", n_rlz)
  for (r in seq_len(n_rlz)) {
    detail <- keep_detail && r == 1L
    run <- perturb_realization(ens$sim[[r]], spec, ens, cfg, diagnostic = detail)
    value[[r]] <- summarize_run(run$cells, ens$dates, cfg)
    if (detail) {
      value[[r]]$detail <- list(
        qm = run$qm[[cfg$cell]],
        base_precip = ens$sim[[r]][[cfg$cell]]$precip,
        pert_precip = run$cells[[cfg$cell]]$precip
      )
    }
  }
  saveRDS(list(key = key, value = value), path)
  value
}

# Statistics --------------------------------------------------------------------

# Correlation that returns NA, rather than warning, when either side is
# constant, as a series can be in a small or degenerate ensemble.
safe_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L || stats::sd(x[ok]) < 1e-9 || stats::sd(y[ok]) < 1e-9) {
    return(NA_real_)
  }
  stats::cor(x[ok], y[ok])
}

lag1 <- function(x) safe_cor(utils::head(x, -1L), utils::tail(x, -1L))

spell_mean <- function(wet, state) {
  runs <- rle(wet)
  mean(runs$lengths[runs$values == state])
}

summarize_run <- function(cells, dates, cfg) {
  year <- as.integer(format(dates, "%Y"))
  month <- as.integer(format(dates, "%m"))
  years <- sort(unique(year))
  n_year <- length(years)
  per_cell <- function(fun, n) vapply(cells, fun, numeric(n))
  by_year <- function(x, fun) as.numeric(tapply(x, year, fun))
  monthly_clim <- function(x, fun) colMeans(tapply(x, list(year, month), fun))

  p_year <- per_cell(function(d) by_year(d$precip, sum), n_year)
  t_year <- per_cell(function(d) by_year(d$temp, mean), n_year)
  e_year <- per_cell(function(d) by_year(d$pet, sum), n_year)
  monthly <- data.frame(
    month = 1:12,
    precip = rowMeans(per_cell(function(d) monthly_clim(d$precip, sum), 12)),
    temp = rowMeans(per_cell(function(d) monthly_clim(d$temp, mean), 12)),
    pet = rowMeans(per_cell(function(d) monthly_clim(d$pet, sum), 12))
  )
  wet_mean <- vapply(cells, function(d) {
    wet <- d$precip > cfg$qm_wet_mm
    m <- tapply(d$precip[wet], list(factor(year[wet], years), factor(month[wet], 1:12)), mean)
    matrix(as.numeric(m), n_year, 12)
  }, matrix(0, n_year, 12))

  focus <- cells[[cfg$cell]]$precip
  focus_wet <- focus[focus >= cfg$stat_wet_mm]
  precip_matrix <- vapply(cells, function(d) d$precip, numeric(length(dates)))
  cross <- stats::cor(precip_matrix)

  list(
    years = years,
    annual = data.frame(year = years, precip = rowMeans(p_year),
                        temp = rowMeans(t_year), pet = rowMeans(e_year)),
    p_year = p_year,
    monthly = monthly,
    wet_mean = wet_mean,
    rx1day = per_cell(function(d) mean(by_year(d$precip, max)), 1),
    q_focus = as.numeric(stats::quantile(focus_wet, cfg$prob_grid, names = FALSE)),
    wet_fraction = rbind(
      gt0 = per_cell(function(d) mean(d$precip > cfg$qm_wet_mm), 1),
      ge1 = per_cell(function(d) mean(d$precip >= cfg$stat_wet_mm), 1)
    ),
    structure = list(
      wet_month = per_cell(function(d) {
        as.numeric(tapply(d$precip >= cfg$stat_wet_mm, month, mean))
      }, 12),
      wet_spell = per_cell(function(d) spell_mean(d$precip >= cfg$stat_wet_mm, TRUE), 1),
      dry_spell = per_cell(function(d) spell_mean(d$precip >= cfg$stat_wet_mm, FALSE), 1),
      lag1 = per_cell(function(d) lag1(d$precip - stats::ave(d$precip, month)), 1),
      precip_temp = per_cell(function(d) {
        safe_cor(d$precip - stats::ave(d$precip, month), d$temp - stats::ave(d$temp, month))
      }, 1),
      cross = cross[lower.tri(cross)],
      cv = apply(p_year, 2, function(x) stats::sd(x) / mean(x))
    )
  )
}

# Rows are x positions, columns realizations.
ensemble_band <- function(m, probs = c(0.05, 0.25, 0.5, 0.75, 0.95)) {
  q <- t(apply(m, 1, stats::quantile, probs = probs, names = FALSE))
  colnames(q) <- sprintf("q%02d", round(100 * probs))
  as.data.frame(q)
}

collect <- function(runs, fun) {
  out <- vapply(runs, fun, numeric(length(fun(runs[[1]]))))
  if (is.matrix(out)) out else matrix(out, nrow = 1L)
}

phase0_table <- function(res) {
  settings <- list(baseline = res$S0, pooled = res$S2_step)
  rows <- list()
  for (r in seq_along(res$S0)) {
    base <- res$S0[[r]]
    for (i in seq_len(ncol(base$p_year))) {
      for (s in names(settings)) {
        run <- settings[[s]][[r]]
        p <- run$p_year[, i]
        rows[[length(rows) + 1L]] <- data.frame(
          setting = s, realization = r, cell = i,
          annual_sd = stats::sd(p),
          annual_cv = stats::sd(p) / mean(p),
          wet_mean_sd = mean(apply(run$wet_mean[, , i], 2, stats::sd, na.rm = TRUE)),
          lag1 = lag1(p),
          anomaly_cor = safe_cor(base$p_year[, i], p)
        )
      }
    }
  }
  tab <- do.call(rbind, rows)
  base_rows <- tab[tab$setting == "baseline", ]
  key <- paste(tab$realization, tab$cell)
  base_key <- paste(base_rows$realization, base_rows$cell)
  idx <- match(key, base_key)
  tab$cv_ratio <- tab$annual_cv / base_rows$annual_cv[idx]
  tab$sd_ratio <- tab$annual_sd / base_rows$annual_sd[idx]
  tab$wet_mean_sd_ratio <- tab$wet_mean_sd / base_rows$wet_mean_sd[idx]
  tab
}

phase0_summary <- function(tab) {
  metrics <- c("annual_cv", "cv_ratio", "sd_ratio", "wet_mean_sd", "wet_mean_sd_ratio",
               "lag1", "anomaly_cor")
  rows <- list()
  for (s in unique(tab$setting)) {
    sub <- tab[tab$setting == s, ]
    for (m in metrics) {
      x <- sub[[m]]
      rows[[length(rows) + 1L]] <- data.frame(
        setting = s, metric = m, median = stats::median(x, na.rm = TRUE),
        min = suppressWarnings(min(x, na.rm = TRUE)),
        max = suppressWarnings(max(x, na.rm = TRUE)), n_na = sum(is.na(x))
      )
    }
  }
  do.call(rbind, rows)
}

# Presentation --------------------------------------------------------------------

COLOURS <- c(
  S0 = "#8C8C8C", S1 = "#E69F00", S2 = "#0072B2",
  M1 = "#009E73", M2 = "#CC79A7", M3 = "#D55E00", Observed = "#000000"
)
LABELS <- c(
  S0 = "S0 baseline",
  S1 = "S1 warm-dry (+2 °C, ×0.85)",
  S2 = "S2 hot-wet (+4 °C, ×1.15)",
  M1 = "M1 mean ×1.15",
  M2 = "M2 variance ×1.5",
  M3 = "M3 mean ×1.15 + tail k = 1.2",
  Observed = "Observed 2000–2020"
)
MONTH_LABELS <- c("J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D")

theme_figure <- function() {
  weathergenr::theme_weathergenr(base_size = 8) +
    theme(
      axis.text = element_text(size = 7, colour = "grey25"),
      axis.title = element_text(size = 8),
      legend.text = element_text(size = 7),
      legend.title = element_text(size = 7),
      legend.key.size = unit(3.5, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.background = element_blank(),
      strip.text = element_text(size = 7, colour = "grey10", margin = margin(2, 2, 2, 2)),
      strip.background = element_rect(fill = "grey92", colour = NA),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.25),
      plot.tag = element_text(size = 9, face = "bold"),
      plot.margin = margin(3, 4, 3, 3)
    )
}

tag_panels <- function(n) list(sprintf("(%s)", letters[seq_len(n)]))

# Stack panel data frames that have different columns into one CSV table.
bind_panels <- function(panels) {
  cols <- unique(unlist(lapply(panels, names)))
  rows <- lapply(names(panels), function(p) {
    d <- panels[[p]]
    for (col in setdiff(cols, names(d))) d[[col]] <- NA
    cbind(panel = p, d[cols])
  })
  do.call(rbind, rows)
}

save_figure <- function(fig, stem, cfg) {
  base <- file.path(cfg$out_dir, stem)
  ggsave(paste0(base, ".png"), fig$plot, width = fig$width, height = fig$height,
         units = "mm", dpi = 300, bg = "white")
  ggsave(paste0(base, ".pdf"), fig$plot, width = fig$width, height = fig$height,
         units = "mm", device = grDevices::cairo_pdf, bg = "white")
  utils::write.csv(fig$data, paste0(base, ".csv"), row.names = FALSE)
  invisible(base)
}

fan_layers <- function(fill_key) {
  list(
    geom_ribbon(aes(ymin = .data$q05, ymax = .data$q95, fill = .data[[fill_key]]), alpha = 0.18),
    geom_ribbon(aes(ymin = .data$q25, ymax = .data$q75, fill = .data[[fill_key]]), alpha = 0.32),
    geom_line(aes(y = .data$q50, colour = .data[[fill_key]]), linewidth = 0.5)
  )
}

# Figure 1: mechanics -------------------------------------------------------------

gamma_map <- function(x, shape0, scale0, shape1, scale1, tail_k = NULL, u0 = 0.95) {
  eps <- 1e-12
  u <- pmin(pmax(stats::pgamma(x, shape = shape0, scale = scale0), eps), 1 - eps)
  if (!is.null(tail_k)) {
    above <- u > u0
    tail_mass <- 1 - u0
    u[above] <- pmin(1 - eps, 1 - tail_mass * ((1 - u[above]) / tail_mass)^tail_k)
  }
  stats::qgamma(u, shape = shape1, scale = scale1)
}

fig_mechanics <- function(res, ens, cfg) {
  det <- res$M1[[1]]$detail
  bg <- det$qm$base_gamma
  i <- which.max(bg$mean)
  m <- bg$month[i]
  shape0 <- bg$shape[i]
  scale0 <- bg$scale[i]
  shape1 <- det$qm$target_gamma$shape[i, 1]
  scale1 <- det$qm$target_gamma$scale[i, 1]
  month <- as.integer(format(ens$dates, "%m"))
  in_month <- month == m & det$base_precip > cfg$qm_wet_mm
  x_obs <- sort(det$base_precip[in_month])
  x_max <- stats::qgamma(0.99, shape = shape1, scale = scale1)
  x_grid <- seq(0.05, x_max, length.out = 400)

  sample_df <- data.frame(x = x_obs, p = (seq_along(x_obs) - 0.5) / length(x_obs),
                          series = "Baseline sample")
  cdf_df <- rbind(
    data.frame(x = x_grid, p = stats::pgamma(x_grid, shape = shape0, scale = scale0),
               series = "Baseline Gamma fit"),
    data.frame(x = x_grid, p = stats::pgamma(x_grid, shape = shape1, scale = scale1),
               series = "M1 target Gamma")
  )
  x90 <- stats::qgamma(0.9, shape = shape0, scale = scale0)
  x90_mapped <- stats::qgamma(0.9, shape = shape1, scale = scale1)
  trace_df <- data.frame(x = c(x90, x90, x90_mapped), y = c(0, 0.9, 0.9),
                         xend = c(x90, x90_mapped, x90_mapped), yend = c(0.9, 0.9, 0))
  cdf_colours <- c(`Baseline sample` = "grey55", `Baseline Gamma fit` = "grey20",
                   `M1 target Gamma` = COLOURS[["M1"]])
  p_a <- ggplot() +
    geom_point(data = sample_df, aes(.data$x, .data$p, colour = .data$series),
               size = 0.35, alpha = 0.5, stroke = 0) +
    geom_line(data = cdf_df, aes(.data$x, .data$p, colour = .data$series), linewidth = 0.6) +
    geom_segment(data = trace_df, aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
                 linewidth = 0.35, colour = "grey15",
                 arrow = grid::arrow(length = unit(1.4, "mm"), type = "closed")) +
    annotate("text", x = x90, y = 0.03, label = sprintf("%.1f", x90), hjust = 1.1,
             size = 7 / .pt, colour = "grey15") +
    annotate("text", x = x90_mapped, y = 0.03, label = sprintf("%.1f", x90_mapped), hjust = -0.1,
             size = 7 / .pt, colour = "grey15") +
    scale_colour_manual(values = cdf_colours, breaks = names(cdf_colours), name = NULL) +
    coord_cartesian(xlim = c(0, x_max), ylim = c(0, 1), expand = FALSE) +
    labs(x = sprintf("Wet-day precipitation, %s (mm/day)", month.abb[m]),
         y = "Cumulative probability") +
    guides(colour = guide_legend(override.aes = list(size = 1.2, alpha = 1, linewidth = 0.6))) +
    theme(legend.position = "inside", legend.position.inside = c(0.98, 0.35),
          legend.justification = c(1, 0.5))

  mean0 <- bg$mean[i]
  var0 <- bg$var[i]
  transfer_df <- rbind(
    data.frame(x = x_grid, y = gamma_map(x_grid, shape0, scale0, shape1, scale1), scenario = "M1"),
    data.frame(x = x_grid, y = gamma_map(x_grid, shape0, scale0, mean0^2 / (1.5 * var0),
                                         1.5 * var0 / mean0), scenario = "M2"),
    data.frame(x = x_grid, y = gamma_map(x_grid, shape0, scale0, shape0, scale0 * 1.15,
                                         tail_k = 1.2), scenario = "M3")
  )
  paired_df <- data.frame(x = det$base_precip[in_month], y = det$pert_precip[in_month])
  m_keys <- c("M1", "M2", "M3")
  p_b <- ggplot() +
    geom_abline(slope = 1, intercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_point(data = paired_df, aes(.data$x, .data$y), colour = COLOURS[["M1"]],
               size = 0.4, alpha = 0.3, stroke = 0) +
    geom_line(data = transfer_df, aes(.data$x, .data$y, colour = .data$scenario,
                                      linetype = .data$scenario), linewidth = 0.6) +
    scale_colour_manual(values = COLOURS[m_keys], labels = LABELS[m_keys], name = NULL) +
    scale_linetype_manual(values = c(M1 = "solid", M2 = "22", M3 = "42"),
                          labels = LABELS[m_keys], name = NULL) +
    coord_cartesian(xlim = c(0, x_max), ylim = c(0, 1.5 * x_max), expand = FALSE) +
    labs(x = "Original wet-day precipitation (mm/day)", y = "Mapped precipitation (mm/day)") +
    theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98),
          legend.justification = c(0, 1), legend.key.width = unit(6, "mm"))

  modes <- c(S1_step = "Step", S2_step = "Step", S1_trans = "Transient", S2_trans = "Transient")
  warm_df <- do.call(rbind, lapply(names(modes), function(id) {
    diff <- collect(res[[id]], function(x) x$annual$temp) - collect(res$S0, function(x) x$annual$temp)
    data.frame(year = res$S0[[1]]$years, value = apply(diff, 1, stats::median),
               scenario = substr(id, 1, 2), mode = modes[[id]])
  }))
  n_year <- length(res$S0[[1]]$years)
  factor_of <- c(S1 = 0.85, S2 = 1.15)
  path_df <- do.call(rbind, lapply(names(modes), function(id) {
    f <- factor_of[[substr(id, 1, 2)]]
    path <- if (modes[[id]] == "Step") rep(f, n_year) else seq(1, 2 * f - 1, length.out = n_year)
    ratio <- collect(res[[id]], function(x) x$annual$precip) /
      collect(res$S0, function(x) x$annual$precip)
    data.frame(year = res$S0[[1]]$years, specified = path, realized = apply(ratio, 1, stats::median),
               scenario = substr(id, 1, 2), mode = modes[[id]])
  }))
  s_keys <- c("S1", "S2")
  scenario_scales <- list(
    scale_colour_manual(values = COLOURS[s_keys], labels = c(S1 = "S1 warm-dry", S2 = "S2 hot-wet"),
                        name = NULL),
    scale_linetype_manual(values = c(Step = "solid", Transient = "22"), name = NULL)
  )
  p_c <- ggplot(warm_df, aes(.data$year, .data$value, colour = .data$scenario,
                             linetype = .data$mode)) +
    geom_line(linewidth = 0.6) +
    scenario_scales +
    labs(x = "Year", y = "Realized warming (°C)") +
    guides(colour = "none", linetype = "none")
  p_d <- ggplot(path_df, aes(.data$year, colour = .data$scenario)) +
    geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.3) +
    geom_line(aes(y = .data$specified, linetype = .data$mode), linewidth = 0.6) +
    geom_point(aes(y = .data$realized, shape = .data$mode), size = 1.1) +
    scenario_scales +
    scale_shape_manual(values = c(Step = 16, Transient = 1), name = NULL) +
    labs(x = "Year", y = "Precipitation factor (–)")
  bottom <- (p_c | p_d) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.key.width = unit(6, "mm"))

  plot <- (p_a | p_b) / bottom + plot_annotation(tag_levels = tag_panels(4))
  data <- bind_panels(list(
    a_sample = sample_df, a_cdf = cdf_df,
    a_trace = data.frame(x = c(x90, x90_mapped), p = 0.9, series = c("baseline P90", "mapped")),
    b_transfer = transfer_df, b_paired_m1 = paired_df,
    c_warming = warm_df, d_factor = path_df
  ))
  list(plot = plot, data = data, width = 180, height = 140,
       info = list(month = m, x90 = x90, x90_mapped = x90_mapped,
                   paired_ratio = range(paired_df$y / paired_df$x)))
}

# Figure 2: seasonal cycle ----------------------------------------------------------

observed_climatology <- function(ens) {
  year <- as.integer(format(ens$obs$date, "%Y"))
  month <- as.integer(format(ens$obs$date, "%m"))
  clim <- function(x, fun) colMeans(tapply(x, list(year, month), fun))
  lat_col <- if ("lat" %in% names(ens$grid)) "lat" else "y"
  per_cell <- lapply(seq_along(ens$obs$data), function(i) {
    d <- ens$obs$data[[i]]
    pet <- weathergenr::calculate_monthly_pet(
      month = month, temp = d$temp, temp_range = d$temp_max - d$temp_min,
      lat_deg = ens$grid[[lat_col]][i]
    )
    cbind(precip = clim(d$precip, sum), temp = clim(d$temp, mean), pet = clim(pet, sum))
  })
  avg <- Reduce(`+`, per_cell) / length(per_cell)
  data.frame(month = 1:12, avg)
}

fig_seasonal <- function(res, ens) {
  variables <- c(precip = "Precipitation (mm/month)", temp = "Mean temperature (°C)",
                 pet = "PET (mm/month)")
  ids <- c(S0 = "S0", S1 = "S1_step", S2 = "S2_step")
  band_df <- do.call(rbind, lapply(names(ids), function(s) {
    do.call(rbind, lapply(names(variables), function(v) {
      m <- collect(res[[ids[[s]]]], function(x) x$monthly[[v]])
      cbind(data.frame(month = 1:12, variable = variables[[v]], scenario = s), ensemble_band(m))
    }))
  }))
  obs <- observed_climatology(ens)
  obs_df <- do.call(rbind, lapply(names(variables), function(v) {
    data.frame(month = 1:12, variable = variables[[v]], scenario = "Observed", value = obs[[v]])
  }))
  band_df$variable <- factor(band_df$variable, levels = variables)
  obs_df$variable <- factor(obs_df$variable, levels = variables)
  keys <- c("S0", "S1", "S2", "Observed")
  plot <- ggplot(band_df, aes(.data$month)) +
    geom_ribbon(aes(ymin = .data$q05, ymax = .data$q95, fill = .data$scenario), alpha = 0.22) +
    geom_line(aes(y = .data$q50, colour = .data$scenario), linewidth = 0.55) +
    geom_point(data = obs_df, aes(y = .data$value, colour = .data$scenario), size = 0.9) +
    facet_wrap(~variable, scales = "free_y", nrow = 1) +
    scale_x_continuous(breaks = 1:12, labels = MONTH_LABELS) +
    scale_colour_manual(values = COLOURS[keys], labels = LABELS[keys], breaks = keys, name = NULL) +
    scale_fill_manual(values = COLOURS[keys], labels = LABELS[keys], breaks = keys, name = NULL) +
    guides(fill = "none", colour = guide_legend(override.aes = list(
      linetype = c(1, 1, 1, 0), shape = c(NA, NA, NA, 16), fill = NA
    ))) +
    labs(x = "Month", y = NULL) +
    theme(legend.position = "bottom", strip.placement = "outside")

  temp_diff <- lapply(c(S1 = "S1_step", S2 = "S2_step"), function(id) {
    collect(res[[id]], function(x) x$monthly$temp) - collect(res$S0, function(x) x$monthly$temp)
  })
  list(plot = plot, data = bind_panels(list(ensemble = band_df, observed = obs_df)),
       width = 180, height = 70, info = list(temp_diff = temp_diff))
}

# Figure 3: daily distribution ------------------------------------------------------

fig_distribution <- function(res, cfg) {
  exceed <- 1 - cfg$prob_grid
  keys <- c("S0", "M1", "M2", "M3")
  q <- lapply(keys, function(s) collect(res[[s]], function(x) x$q_focus))
  names(q) <- keys
  level_df <- do.call(rbind, lapply(keys, function(s) {
    cbind(data.frame(exceedance = exceed, scenario = s), ensemble_band(q[[s]]))
  }))
  ratio_df <- do.call(rbind, lapply(keys[-1], function(s) {
    cbind(data.frame(exceedance = exceed, scenario = s), ensemble_band(q[[s]] / q$S0))
  }))
  x_scale <- scale_x_continuous(
    transform = scales::transform_compose(scales::transform_log10(), scales::transform_reverse()),
    breaks = c(0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001),
    labels = c("0.5", "0.2", "0.1", "0.05", "0.02", "0.01", "0.005", "0.002", "0.001")
  )
  # Fixed limits give both panels identical scales, so the collected legend
  # merges into one key even though S0 is absent from the ratio panel.
  short <- c(S0 = "S0 baseline", M1 = "M1 mean ×1.15", M2 = "M2 variance ×1.5",
             M3 = "M3 tail, k = 1.2")
  colour_scales <- list(
    scale_colour_manual(values = COLOURS[keys], labels = short, limits = keys, name = NULL),
    scale_fill_manual(values = COLOURS[keys], labels = short, limits = keys, name = NULL),
    scale_linetype_manual(values = c(S0 = "solid", M1 = "solid", M2 = "22", M3 = "42"),
                          labels = short, limits = keys, name = NULL)
  )
  band <- function() {
    list(
      geom_ribbon(aes(ymin = .data$q05, ymax = .data$q95, fill = .data$scenario), alpha = 0.2),
      geom_line(aes(y = .data$q50, colour = .data$scenario, linetype = .data$scenario),
                linewidth = 0.55)
    )
  }
  p_top <- ggplot(level_df, aes(.data$exceedance)) +
    geom_vline(xintercept = 0.05, colour = "grey60", linewidth = 0.3) +
    band() + x_scale + colour_scales +
    labs(x = NULL, y = "Wet-day precipitation (mm/day)") +
    guides(colour = guide_legend(ncol = 2), fill = guide_legend(ncol = 2),
           linetype = guide_legend(ncol = 2)) +
    theme(axis.text.x = element_blank(), legend.key.width = unit(6, "mm"))
  p_bottom <- ggplot(ratio_df, aes(.data$exceedance)) +
    geom_hline(yintercept = c(1, 1.15), colour = "grey60", linewidth = 0.3,
               linetype = c("solid", "22")) +
    geom_vline(xintercept = 0.05, colour = "grey60", linewidth = 0.3) +
    band() + x_scale + colour_scales +
    labs(x = "Wet-day exceedance probability", y = "Quantile ratio, perturbed / S0") +
    guides(colour = "none", fill = "none", linetype = "none")
  plot <- (p_top / p_bottom) +
    plot_layout(guides = "collect", heights = c(1.15, 1)) +
    plot_annotation(tag_levels = tag_panels(2)) &
    theme(legend.position = "bottom")
  list(plot = plot, data = bind_panels(list(a_quantile = level_df, b_ratio = ratio_df)),
       width = 90, height = 125, info = list(ratio = ratio_df))
}

# Figure 4: transient trajectories ----------------------------------------------------

fig_transient <- function(res) {
  years <- res$S0[[1]]$years
  n_year <- length(years)
  spec <- list(S1 = list(id = "S1_trans", f = 0.85, delta = 2),
               S2 = list(id = "S2_trans", f = 1.15, delta = 4))
  variables <- c(precip = "Annual precipitation (mm/yr)", temp = "Annual mean temperature (°C)")
  fan <- function(runs, v) ensemble_band(collect(runs, function(x) x$annual[[v]]))
  fan_rows <- list()
  path_rows <- list()
  for (s in names(spec)) {
    column <- LABELS[[s]]
    for (v in names(variables)) {
      fan_rows[[length(fan_rows) + 1L]] <- cbind(
        data.frame(year = years, variable = variables[[v]], column = column, series = "S0"),
        fan(res$S0, v))
      fan_rows[[length(fan_rows) + 1L]] <- cbind(
        data.frame(year = years, variable = variables[[v]], column = column, series = s),
        fan(res[[spec[[s]]$id]], v))
      base_mean <- rowMeans(collect(res$S0, function(x) x$annual[[v]]))
      imposed <- if (v == "precip") {
        base_mean * seq(1, 2 * spec[[s]]$f - 1, length.out = n_year)
      } else {
        base_mean + seq(0, 2 * spec[[s]]$delta, length.out = n_year)
      }
      path_rows[[length(path_rows) + 1L]] <- data.frame(
        year = years, variable = variables[[v]], column = column, imposed = imposed)
    }
  }
  fan_df <- do.call(rbind, fan_rows)
  path_df <- do.call(rbind, path_rows)
  for (col in c("variable", "column")) {
    lv <- if (col == "variable") variables else LABELS[names(spec)]
    fan_df[[col]] <- factor(fan_df[[col]], levels = lv)
    path_df[[col]] <- factor(path_df[[col]], levels = lv)
  }
  keys <- c("S0", "S1", "S2")
  fan_df$series <- factor(fan_df$series, levels = keys)
  plot <- ggplot(fan_df, aes(.data$year, group = .data$series)) +
    fan_layers("series") +
    geom_line(data = path_df, mapping = aes(.data$year, .data$imposed, linetype = "Imposed path"),
              inherit.aes = FALSE, colour = "grey10", linewidth = 0.45) +
    facet_grid(variable ~ column, scales = "free_y", switch = "y") +
    scale_colour_manual(values = COLOURS[keys], labels = LABELS[keys], breaks = keys, name = NULL) +
    scale_fill_manual(values = COLOURS[keys], labels = LABELS[keys], breaks = keys, name = NULL) +
    scale_linetype_manual(values = c(`Imposed path` = "22"), name = NULL) +
    labs(x = "Year", y = NULL) +
    theme(legend.position = "bottom", strip.placement = "outside",
          legend.key.width = unit(6, "mm"))
  list(plot = plot, data = bind_panels(list(fan = fan_df, imposed = path_df)),
       width = 180, height = 115)
}

# Figure 5: preserved structure -------------------------------------------------------

fig_structure <- function(res) {
  stats_spec <- c(
    wet_month = "Wet-day fraction, monthly",
    wet_spell = "Wet-spell length (days)",
    dry_spell = "Dry-spell length (days)",
    lag1 = "Lag-1 autocorrelation",
    cross = "Cross-cell correlation",
    precip_temp = "P–T anomaly correlation",
    cv = "Interannual CV, annual P"
  )
  rows <- list()
  for (r in seq_along(res$S0)) {
    for (s in names(stats_spec)) {
      x <- as.vector(res$S0[[r]]$structure[[s]])
      y <- as.vector(res$S2_step[[r]]$structure[[s]])
      rows[[length(rows) + 1L]] <- data.frame(statistic = stats_spec[[s]], realization = r,
                                              baseline = x, perturbed = y)
    }
  }
  pts <- do.call(rbind, rows)
  pts$statistic <- factor(pts$statistic, levels = stats_spec)
  plot <- ggplot(pts, aes(.data$baseline, .data$perturbed)) +
    geom_blank(aes(x = .data$perturbed, y = .data$baseline)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey55", linewidth = 0.3) +
    geom_point(colour = COLOURS[["S2"]], size = 0.6, alpha = 0.45, stroke = 0) +
    facet_wrap(~statistic, scales = "free", ncol = 4) +
    labs(x = "S0 baseline", y = "S2 hot-wet, step")
  list(plot = plot, data = pts, width = 180, height = 95)
}

# Figure 6: response surfaces -----------------------------------------------------------

surface_data <- function(res, cfg) {
  pct <- function(x, x0) mean(100 * (x / x0 - 1))
  s0 <- res$S0
  ann_p <- function(runs) collect(runs, function(x) mean(x$annual$precip))
  ann_e <- function(runs) collect(runs, function(x) mean(x$annual$pet))
  rx1 <- function(runs) collect(runs, function(x) mean(x$rx1day))
  rows <- list()
  for (d in cfg$grid_delta) {
    t_runs <- res[[temp_id(d, 1)]]
    for (f in cfg$grid_factor) {
      p_runs <- res[[factor_id(f)]]
      rows[[length(rows) + 1L]] <- data.frame(
        delta = d, factor = f,
        precip = pct(ann_p(p_runs), ann_p(s0)),
        rx1day = pct(rx1(p_runs), rx1(s0)),
        pet = pct(ann_e(t_runs), ann_e(s0)),
        aridity = pct(ann_p(p_runs) / ann_e(t_runs), ann_p(s0) / ann_e(s0))
      )
    }
  }
  pet_rows <- list()
  for (r in cfg$grid_range) {
    for (d in cfg$grid_delta) {
      pet_rows[[length(pet_rows) + 1L]] <- data.frame(
        delta = d, range_factor = r, pet = pct(ann_e(res[[temp_id(d, r)]]), ann_e(s0)))
    }
  }
  list(grid = do.call(rbind, rows), pet = do.call(rbind, pet_rows))
}

contour_paths <- function(grid, z, breaks) {
  xs <- sort(unique(grid$delta))
  ys <- sort(unique(grid$factor))
  zm <- matrix(NA_real_, length(xs), length(ys))
  zm[cbind(match(grid$delta, xs), match(grid$factor, ys))] <- grid[[z]]
  lines <- grDevices::contourLines(xs, ys, zm, levels = breaks)
  if (length(lines) == 0L) {
    return(NULL)
  }
  paths <- do.call(rbind, lapply(seq_along(lines), function(k) {
    data.frame(id = k, level = lines[[k]]$level, x = lines[[k]]$x, y = lines[[k]]$y)
  }))
  # One label per level, at the vertex nearest (dT = 3, factor = 1.0) in
  # axis-normalized units: between the S1 and S2 markers, so labels avoid them.
  dist <- ((paths$x - 3) / diff(range(xs)))^2 + ((paths$y - 1) / diff(range(ys)))^2
  labels <- do.call(rbind, lapply(split(seq_len(nrow(paths)), paths$level), function(k) {
    paths[k[which.min(dist[k])], ]
  }))
  list(paths = paths, labels = labels)
}

fig_surfaces <- function(res, cfg) {
  sd <- surface_data(res, cfg)
  marks <- data.frame(delta = c(2, 4), factor = c(0.85, 1.15), label = c("S1", "S2"))
  panels <- c(precip = "Annual precipitation", rx1day = "Rx1day (mean annual max)",
              pet = "Annual PET", aridity = "Aridity index P/PET")
  tile_panel <- function(z) {
    lim <- max(abs(sd$grid[[z]]), 1e-6)
    breaks <- pretty(c(-lim, lim), n = 8)
    breaks <- breaks[abs(breaks) < lim & breaks != 0]
    cl <- contour_paths(sd$grid, z, breaks)
    # Teal reads as wetter throughout, so PET (more = drier) takes reversed poles.
    poles <- if (z == "pet") c("#018571", "#A6611A") else c("#A6611A", "#018571")
    p <- ggplot(sd$grid, aes(.data$delta, .data$factor)) +
      geom_tile(aes(fill = .data[[z]])) +
      scale_fill_gradient2(low = poles[1], mid = "#F5F5F5", high = poles[2], midpoint = 0,
                           limits = c(-lim, lim), na.value = "white",
                           name = paste0(panels[[z]], ", change (%)"))
    if (!is.null(cl)) {
      p <- p +
        geom_path(data = cl$paths, aes(.data$x, .data$y, group = .data$id),
                  colour = "grey25", linewidth = 0.3) +
        geom_label(data = cl$labels, aes(.data$x, .data$y, label = format(.data$level)),
                   size = 7 / .pt, label.padding = unit(0.3, "mm"), border.colour = NA,
                   fill = "white", alpha = 0.8, colour = "grey15")
    }
    p +
      geom_point(data = marks, shape = 21, fill = "white", colour = "black", size = 1.6, stroke = 0.4) +
      geom_text(data = marks, aes(label = .data$label), nudge_x = 0.14, hjust = 0, size = 7 / .pt,
                colour = "black") +
      scale_x_continuous(breaks = cfg$grid_delta, expand = c(0, 0)) +
      scale_y_continuous(breaks = cfg$grid_factor, expand = c(0, 0)) +
      labs(x = "Warming ΔT (°C)", y = "Wet-day mean factor (–)") +
      guides(fill = guide_colourbar(title.position = "top", barwidth = unit(28, "mm"),
                                    barheight = unit(1.8, "mm"))) +
      theme(legend.position = "bottom", panel.grid.major = element_blank())
  }
  range_cols <- c(`0.9` = "#9ECAE1", `1` = "#4292C6", `1.1` = "#08306B")
  pet_df <- sd$pet
  pet_df$range <- factor(format(pet_df$range_factor), levels = format(cfg$grid_range))
  names(range_cols) <- levels(pet_df$range)
  ends <- pet_df[pet_df$delta == max(cfg$grid_delta), ]
  p_e <- ggplot(pet_df, aes(.data$delta, .data$pet, colour = .data$range)) +
    geom_line(linewidth = 0.55) +
    geom_point(size = 0.9) +
    geom_text(data = ends, aes(label = paste0("×", trimws(.data$range))), hjust = -0.25,
              size = 7 / .pt, colour = "grey15") +
    scale_colour_manual(values = range_cols, name = "Diurnal range factor") +
    scale_x_continuous(breaks = cfg$grid_delta, expand = expansion(mult = c(0.03, 0.25))) +
    labs(x = "Warming ΔT (°C)", y = "Annual PET change (%)") +
    theme(legend.position = "bottom") +
    guides(colour = guide_legend(title.position = "top"))
  plot <- wrap_plots(c(lapply(names(panels), tile_panel), list(p_e)), ncol = 3) +
    plot_annotation(tag_levels = tag_panels(5))
  data <- bind_panels(list(surface = sd$grid, pet_range = sd$pet,
                           markers = marks))
  list(plot = plot, data = data, width = 180, height = 135, info = sd)
}

# Checks, captions and reporting ------------------------------------------------------

git_output <- function(...) {
  out <- tryCatch(system2("git", c(...), stdout = TRUE, stderr = FALSE),
                  error = function(e) NA_character_, warning = function(w) NA_character_)
  if (length(out) == 0L) "" else out
}

equivalence_check <- function(ens, cfg) {
  rep12 <- function(x) rep(x, 12)
  spec <- list(args = list(temp_delta = rep12(3), precip_mean_factor = rep12(1),
                           temp_transient = FALSE, precip_transient = FALSE),
               temp_only = FALSE)
  full <- summarize_run(perturb_realization(ens$sim[[1]], spec, ens, cfg)$cells, ens$dates, cfg)
  list(full = full)
}

write_checks <- function(res, figs, eq, phase0, cfg) {
  sd <- figs$fig6$info
  node <- sd$grid[sd$grid$delta == 0 & abs(sd$grid$factor - 1) < 1e-9, ]
  row0 <- sd$grid[sd$grid$delta == 0, ]
  ratio <- figs$fig3$info$ratio
  body <- function(s) ratio[ratio$scenario == s & ratio$exceedance >= 0.05 - 1e-9, "q50"]
  tail_at <- function(s, e) ratio[ratio$scenario == s & abs(ratio$exceedance - e) < 1e-9, "q50"]
  t_diff <- figs$fig2$info$temp_diff
  pair <- figs$fig1$info$paired_ratio
  p_full <- eq$full$p_year
  p_split <- res[[factor_id(1)]][[1]]$p_year
  e_full <- eq$full$annual$pet
  e_split <- res[[temp_id(3, 1)]][[1]]$annual$pet
  cv <- phase0$cv_ratio[phase0$setting == "pooled"]
  lines <- c(
    "# Numeric sanity checks",
    "",
    sprintf("Mode: %s; %d realizations x %d years.", cfg$mode, length(res$S0),
            length(res$S0[[1]]$years)),
    "",
    "## Figure 1(b): realized M1 pairs, cell 1, plotted month",
    sprintf("- perturbed / baseline wet-day value: min %.4f, max %.4f (one factor per calendar month expected)",
            pair[1], pair[2]),
    "",
    "## Figure 2: perturbed minus baseline monthly temperature",
    sprintf("- S1 (delta +2): min %.6f, max %.6f degC", min(t_diff$S1), max(t_diff$S1)),
    sprintf("- S2 (delta +4): min %.6f, max %.6f degC", min(t_diff$S2), max(t_diff$S2)),
    "",
    "## Figure 3: paired quantile ratio, cell 1 (ensemble median)",
    sprintf("- M1, exceedance 0.5 to 0.05: min %.4f, max %.4f", min(body("M1")), max(body("M1"))),
    sprintf("- M1 at exceedance 0.01 / 0.001: %.4f / %.4f", tail_at("M1", 0.01), tail_at("M1", 0.001)),
    sprintf("- M3, exceedance 0.5 to 0.05: min %.4f, max %.4f", min(body("M3")), max(body("M3"))),
    sprintf("- M3 at exceedance 0.02 / 0.01 / 0.001: %.4f / %.4f / %.4f", tail_at("M3", 0.02),
            tail_at("M3", 0.01), tail_at("M3", 0.001)),
    sprintf("- M2 at exceedance 0.5 / 0.01: %.4f / %.4f", tail_at("M2", 0.5), tail_at("M2", 0.01)),
    "",
    "## Figure 6: node (dT = 0, factor = 1.0), % change from S0",
    sprintf("- precip %.4f; rx1day %.4f; pet %.4f; aridity %.4f", node$precip, node$rx1day,
            node$pet, node$aridity),
    "- Annual precipitation change along dT = 0 against 100 (factor - 1):",
    sprintf("  - factor %.2f: %.3f%% (expected %.1f%%)", row0$factor, row0$precip,
            100 * (row0$factor - 1)),
    "",
    "## Separable-grid equivalence (realization 1, full call dT = 3, factor 1.0)",
    sprintf("- max |annual precip, full - split|: %.3g mm", max(abs(p_full - p_split))),
    sprintf("- max |annual PET, full - split|: %.3g mm", max(abs(e_full - e_split))),
    "",
    "## Interannual variability, S2 step against S0",
    sprintf("- Annual precipitation CV ratio, median %.3f (range %.3f to %.3f); a pure rescaling gives 1",
            stats::median(cv), min(cv), max(cv))
  )
  writeLines(lines, file.path(cfg$out_dir, "checks.md"), useBytes = FALSE)
  invisible(lines)
}

write_captions <- function(res, figs, ens, cfg) {
  n_rlz <- length(res$S0)
  years <- range(res$S0[[1]]$years)
  ens_txt <- sprintf("%d stochastic realizations of %d calendar years (%d–%d) generated from the Ntoum ERA5 fixture (six 0.25° cells)",
                     n_rlz, diff(years) + 1L, years[1], years[2])
  cell <- ens$grid[cfg$cell, ]
  cell_txt <- sprintf("cell %d (%.2f°E, %.2f°N)", cfg$cell, cell$x, cell$y)
  m <- figs$fig1$info$month
  band <- "Bands span the 5th–95th percentiles across realizations; lines are ensemble medians."
  step_txt <- "S1 warm-dry: +2 °C, wet-day mean ×0.85; S2 hot-wet: +4 °C, wet-day mean ×1.15; same factor in every month, variance scaled with the mean, package defaults otherwise (including the pooled monthly mean correction and a mapping wet-day threshold of 0 mm)."
  caps <- c(
    "# Figure captions",
    "",
    sprintf("Generated by `dev/scripts/perturbation-figures.R` (%s mode). Statistics use wet days with precipitation ≥ %g mm/day.",
            cfg$mode, cfg$stat_wet_mm),
    "",
    "## Figure 1 — fig1-mechanics",
    "",
    sprintf("How the perturbation transforms daily values. (a) Gamma quantile mapping for %s, %s, realization 1: empirical baseline CDF of wet-day (> 0 mm) precipitation (points), fitted baseline Gamma and M1 target Gamma (mean ×1.15, variance ×1.15²). Arrows trace the baseline 90th percentile (%.1f mm/day) through its probability to the mapped value (%.1f mm/day) before the pooled mean correction. (b) Analytic transfer functions for M1 (mean ×1.15), M2 (variance ×1.5, mean unchanged, scale_var_with_mean = FALSE) and M3 (M1 plus tail transform above probability 0.95, k = 1.2), with the 1:1 line; faint points are the realized M1 pairs for the same month and cell, after the pooled correction rescales each calendar month's wet days by one factor so that their mean over all years meets the target. (c) Realized annual-mean warming, area mean of six cells, perturbed minus baseline within each realization (ensemble median), for S1 and S2 in step and transient mode. (d) Specified precipitation-factor path (lines) and realized ratio of annual area-mean precipitation, perturbed over baseline within each realization (points, ensemble median). %s Ensemble: %s.",
            cell_txt, month.name[m], figs$fig1$info$x90, figs$fig1$info$x90_mapped, step_txt, ens_txt),
    "",
    "## Figure 2 — fig2-seasonal-cycle",
    "",
    sprintf("Monthly climatology of area-mean (six-cell) precipitation, mean temperature and Hargreaves PET for the baseline ensemble (S0) and the step scenarios S1 and S2. One climatology is computed per realization; %s Black points: observed climatology 2000–2020 (PET computed from observed temperature with the same Hargreaves method). %s Ensemble: %s.",
            band, step_txt, ens_txt),
    "",
    "## Figure 3 — fig3-daily-distribution",
    "",
    sprintf("Daily wet-day precipitation distribution for %s. (a) Wet-day (≥ %g mm/day) quantiles against exceedance probability, pooled over years within each realization, for S0 and the step scenarios M1 (mean ×1.15, variance scaled with the mean), M2 (variance ×1.5, mean unchanged) and M3 (M1 plus tail amplification above baseline probability 0.95, k = 1.2); no warming. (b) Paired quantile ratio, perturbed over S0 within the same realization. Reference lines: ratio 1 (solid), mean factor 1.15 (dashed), and exceedance 0.05, where the tail transform starts; that threshold is defined on the fitted Gamma of > 0 mm days, so it falls near, not exactly at, exceedance 0.05 of ≥ 1 mm days. %s Ensemble: %s.",
            cell_txt, cfg$stat_wet_mm, band, ens_txt),
    "",
    "## Figure 4 — fig4-transient",
    "",
    sprintf("Annual area-mean precipitation and mean temperature under the transient ramp for S1 and S2 (factors ramp linearly from 1 to 2f − 1, warming from 0 to 2ΔT, so each averages to its stated value). Grey: baseline ensemble S0; colour: perturbed. Dark bands span the 25th–75th and light bands the 5th–95th percentiles across realizations; lines are ensemble medians. Dashed: imposed path, baseline ensemble mean × factor path (precipitation) or + warming path (temperature). Ensemble: %s.",
            ens_txt),
    "",
    "## Figure 5 — fig5-preserved-structure",
    "",
    sprintf("Statistics the perturbation should leave unchanged: S2 hot-wet in step mode against the baseline S0, one point per cell and realization (wet-day fraction: per cell, realization and month; cross-cell correlation: per cell pair and realization), with the 1:1 line; axes share one range within each panel. Wet days are ≥ %g mm/day. Lag-1 autocorrelation and the precipitation–temperature correlation use daily anomalies about calendar-month means. Interannual CV is the standard deviation over mean of annual totals per cell. Ensemble: %s.",
            cfg$stat_wet_mm, ens_txt),
    "",
    "## Figure 6 — fig6-response-surfaces",
    "",
    sprintf("Climate indices across the stress-test grid of step changes, ΔT ∈ {%s} °C × wet-day mean factor ∈ {%s}, as ensemble-mean percentage change from S0 (computed per realization, then averaged) of area-mean (six-cell) values: (a) annual precipitation; (b) Rx1day, the mean annual maximum daily precipitation, computed per cell then averaged; (c) annual Hargreaves PET; (d) aridity index, annual precipitation over annual PET. Labelled lines are contours; open circles mark S1 and S2. Colour scales are centred on zero, with teal for the wetter direction: in (c) the poles are reversed, so a PET increase is brown. (e) Annual PET change against ΔT for diurnal-range factors 0.9, 1.0 and 1.1. Diurnal range unchanged in (a)–(d); variance scaled with the mean. Precipitation and temperature were perturbed in separate calls and combined, which is exact because the mapping and PET read disjoint variables (verified at one node; see checks.md). Ensemble: %d realizations.",
            paste(cfg$grid_delta, collapse = ", "), paste(format(cfg$grid_factor), collapse = ", "), n_rlz)
  )
  writeLines(enc2utf8(caps), file.path(cfg$out_dir, "captions.md"), useBytes = TRUE)
}

write_run_info <- function(cfg, ens) {
  fixture <- system.file("extdata", "ntoum_era5_data.nc", package = "weathergenr")
  dirty <- git_output("status", "--short")
  generated_with <- if (is.null(ens$generated_with)) "not recorded" else ens$generated_with
  info <- c(
    sprintf("Command: Rscript dev/scripts/perturbation-figures.R%s",
            if (cfg$mode == "smoke") " smoke" else ""),
    sprintf("Run at: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    sprintf("Git: %s on %s; %d uncommitted paths (working-tree package via load_all)",
            git_output("rev-parse", "--short", "HEAD")[1],
            git_output("rev-parse", "--abbrev-ref", "HEAD")[1], sum(nzchar(dirty))),
    sprintf("Ensemble generated with: %s", generated_with),
    sprintf("Fixture: %s (md5 %s)", basename(fixture), unname(tools::md5sum(fixture))),
    sprintf("R %s; weathergenr %s; ggplot2 %s; patchwork %s", getRversion(),
            utils::packageVersion("weathergenr"), utils::packageVersion("ggplot2"),
            utils::packageVersion("patchwork")),
    "",
    "Config:",
    utils::capture.output(utils::str(cfg, vec.len = 12, give.attr = FALSE))
  )
  writeLines(info, file.path(cfg$out_dir, "run-info.txt"))
}

# Main ------------------------------------------------------------------------------

# Perturbs `ens` under every scenario and writes the figures, tables and notes.
render_all <- function(ens, cfg) {
  # Saved plots use explicit files; discard incidental device drawing.
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  theme_set(theme_figure())

  specs <- scenario_specs(cfg)
  res <- list()
  for (id in names(specs)) {
    res[[id]] <- run_scenario(id, specs[[id]], ens, cfg, keep_detail = id == "M1")
  }
  res$S0 <- res[[temp_id(0, 1)]]

  phase0 <- phase0_table(res)
  utils::write.csv(phase0, file.path(cfg$out_dir, "phase0-variance.csv"), row.names = FALSE)
  summary0 <- phase0_summary(phase0)
  utils::write.csv(summary0, file.path(cfg$out_dir, "phase0-summary.csv"), row.names = FALSE)
  wet <- rbind(
    fixture_gt0 = vapply(ens$obs$data, function(d) mean(d$precip > cfg$qm_wet_mm), 1),
    fixture_ge1 = vapply(ens$obs$data, function(d) mean(d$precip >= cfg$stat_wet_mm), 1),
    ensemble_gt0 = rowMeans(collect(res$S0, function(x) x$wet_fraction["gt0", ])),
    ensemble_ge1 = rowMeans(collect(res$S0, function(x) x$wet_fraction["ge1", ]))
  )
  utils::write.csv(data.frame(definition = rownames(wet), wet, mean = rowMeans(wet)),
                   file.path(cfg$out_dir, "wet-day-fractions.csv"), row.names = FALSE)
  print(summary0, digits = 4)

  figs <- list(
    fig1 = fig_mechanics(res, ens, cfg),
    fig2 = fig_seasonal(res, ens),
    fig3 = fig_distribution(res, cfg),
    fig4 = fig_transient(res),
    fig5 = fig_structure(res),
    fig6 = fig_surfaces(res, cfg)
  )
  stems <- c(fig1 = "fig1-mechanics", fig2 = "fig2-seasonal-cycle",
             fig3 = "fig3-daily-distribution", fig4 = "fig4-transient",
             fig5 = "fig5-preserved-structure", fig6 = "fig6-response-surfaces")
  for (f in names(stems)) save_figure(figs[[f]], stems[[f]], cfg)
  eq <- equivalence_check(ens, cfg)
  writeLines(write_checks(res, figs, eq, phase0, cfg))
  write_captions(res, figs, ens, cfg)
  write_run_info(cfg, ens)
  message("Finished. Outputs in ", cfg$out_dir)
  invisible(figs)
}

main <- function() {
  if (!file.exists("DESCRIPTION") || !dir.exists("R")) {
    stop("Run this script from the weathergenr repository root.", call. = FALSE)
  }
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 1L || (length(args) == 1L && !identical(args, "smoke"))) {
    stop("Usage: Rscript dev/scripts/perturbation-figures.R [smoke]", call. = FALSE)
  }
  mode <- if (length(args) == 1L) "smoke" else "full"
  pkgload::load_all(".", quiet = TRUE)
  cfg <- make_config(mode)
  dir.create(file.path(cfg$out_dir, "cache"), recursive = TRUE, showWarnings = FALSE)
  message("Mode: ", mode, "; outputs: ", normalizePath(cfg$out_dir, winslash = "/"))
  render_all(load_ensemble(cfg), cfg)
}

if (sys.nframe() == 0L) main()
