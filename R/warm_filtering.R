#' Filter and sample WARM realizations using distributional, tail, and spectral criteria
#'
#' @description
#' Filters an ensemble of annual WARM realizations against an observed annual
#' reference series. Filtering is based on three families of criteria:
#' distributional moments, tail mass behavior, and spectral similarity from the
#' global wavelet spectrum.
#'
#' The function computes pass or fail vectors for each filter family and builds
#' a candidate pool. If the pool is smaller than the requested sample size, the
#' function relaxes thresholds iteratively until enough candidates are found or
#' the maximum number of relaxation iterations is reached.
#'
#' Relaxation is adaptive. At each iteration, the currently most restrictive
#' active filter is relaxed, defined as the filter with the lowest pass rate
#' among the active filters. This is constrained by the relaxation order given
#' in \code{relax_order}, which sets which filters are eligible to be relaxed
#' and how wavelet relaxation is parameterized. The wavelet criterion is
#' switched off when it still admits too few series at its loosest bounds.
#'
#' If the pool is still smaller than \code{n_select} after relaxation, a
#' deterministic fallback selects the \code{n_select} realizations with the
#' smallest absolute relative mean difference.
#'
#' @section One observed record:
#' Every criterion compares the candidates with the whole observed record, the
#' same record the WARM components were fitted to. Neither series is truncated:
#' the observed and simulated series may differ in length, and each statistic is
#' computed on each series in full.
#'
#' The mean, standard deviation and tail mass need no common length. Truncating
#' the observed record to the simulated length used to make them score the
#' candidates against a different period than the one they were simulated from:
#' when that period was calmer or wetter than the whole record, the standard
#' deviation and tail criteria could not be met at their default bounds.
#'
#' The spectral criterion does depend on length, because a longer record
#' resolves longer periods. It therefore compares the spectra only at periods
#' inside the cone of influence of the shorter series, where both spectra rest
#' on data rather than edge effects. Observed peaks beyond that range are left
#' out of peak matching and counted in the spectral diagnostics. Both series
#' need at least 16 years, the wavelet minimum; at that length six periods are
#' compared.
#'
#' The default bounds in \code{\link{filter_warm_bounds_defaults}} are relative
#' differences, so a simulated series shorter than the observed record passes
#' the moment criteria less often purely through its larger sampling error.
#'
#' @param obs_series Numeric vector. Observed annual series used as the
#'   reference target.
#' @param sim_series Numeric matrix. Simulated annual realizations with years
#'   in rows and realizations in columns.
#' @param n_select Integer scalar. Number of realizations to return in the
#'   \code{selected} element.
#' @param seed Integer scalar or NULL. If provided, sets the random seed used
#'   for sampling within the final candidate pool.
#' @param relax_order Character vector. Relaxation priority ordering for the
#'   filter families. Must contain exactly: \code{"mean"}, \code{"sd"},
#'   \code{"tail_low"}, \code{"tail_high"}, \code{"wavelet"}.
#' @param filter_bounds Named list. Overrides for filtering thresholds and
#'   relaxation controls. Keys must be snake case and match those returned by
#'   \code{filter_warm_bounds_defaults()}.
#' @param wavelet_args Named list. Parameters passed to
#'   \code{analyze_wavelet_spectrum()} for observed and simulated series.
#'   Expected entries include \code{signif_level}, \code{noise_type},
#'   \code{period_lower_limit}, and \code{detrend}.
#' @param modwt_n_levels Integer or NULL. Number of MODWT levels used in WARM.
#'   This value is used only for diagnostics. If NULL, a value is estimated from
#'   the observed record length.
#' @param plot_style Optional presentation list; see the Plot styles section of
#'   \code{\link{export_weather_plot}}. Default NULL uses the package's design.
#' @param make_plots Logical scalar. If TRUE, compute diagnostic plots for the
#'   selected realizations and return them in \code{plots}.
#' @param parallel,n_cores Not used. All series are analyzed at once on one core,
#'   which is faster than starting worker processes.
#' @param cache_gws Logical scalar. If TRUE, cache simulated global wavelet
#'   spectra for diagnostics; this can increase memory use.
#' @param verbose Logical scalar. If TRUE, logs a short summary: the bounds
#'   that were relaxed, the pass rate of each criterion, and how many candidates
#'   pass. The single relaxation steps are in \code{diagnostics$relax_log}.
#'
#' @return Named list with the following elements:
#' \describe{
#'   \item{pool}{Numeric matrix. Candidate pool of realizations that passed the
#'   final set of filters. Subset of columns from \code{sim_series}.}
#'   \item{selected}{Numeric matrix. The \code{n_select} realizations chosen from
#'   the pool. Subset of columns from \code{sim_series}.}
#'   \item{summary}{Data frame. Pass counts and pass rates for each filter
#'   family, plus the selection mode used.}
#'   \item{diagnostics}{List. Series lengths, relaxation log, spectral
#'   diagnostics, spectral metrics, and the final bounds used. When
#'   \code{cache_gws = TRUE}, includes \code{gws_cache}.}
#'   \item{plots}{NULL or a named list of ggplot objects when
#'   \code{make_plots = TRUE}.}
#' }
#'
#' @importFrom utils modifyList
#' @importFrom stats acf median runif setNames cor var quantile
#' @export
filter_warm_pool <- function(
    obs_series = NULL,
    sim_series = NULL,
    n_select = 5,
    seed = NULL,
    relax_order = c("wavelet", "sd", "tail_low", "tail_high", "mean"),
    filter_bounds = list(),
    wavelet_args = list(
      signif_level = 0.80,
      noise_type = "red",
      period_lower_limit = 2,
      detrend = TRUE
    ),
    modwt_n_levels = NULL,
    make_plots = FALSE,
    parallel = FALSE,
    n_cores = NULL,
    cache_gws = FALSE,
    verbose = FALSE,
    plot_style = NULL
) {

  # ---------------------------------------------------------------------------
  # Input validation
  # ---------------------------------------------------------------------------
  if (is.null(obs_series) || !is.numeric(obs_series) || !is.vector(obs_series)) {
    stop("'obs_series' must be a numeric vector.", call. = FALSE)
  }
  if (is.null(sim_series) || !is.matrix(sim_series) || !is.numeric(sim_series)) {
    stop("'sim_series' must be a numeric matrix.", call. = FALSE)
  }
  if (!is.numeric(n_select) || length(n_select) != 1L || !is.finite(n_select) || n_select < 1) {
    stop("'n_select' must be a positive integer.", call. = FALSE)
  }
  n_select <- as.integer(n_select)

  .validate_plot_style(plot_style)
  make_plots <- isTRUE(make_plots)
  verbose <- isTRUE(verbose)

  cache_gws <- isTRUE(cache_gws)

  n_obs0 <- length(obs_series)
  n_sim0 <- nrow(sim_series)
  n_rlz  <- ncol(sim_series)

  if (n_rlz < n_select) {
    warning("n_select exceeds number of series; returning at most ncol(sim_series).", call. = FALSE)
    n_select <- n_rlz
  }

  # ---------------------------------------------------------------------------
  # Relaxation order
  # ---------------------------------------------------------------------------
  allowed <- c("mean", "sd", "tail_low", "tail_high", "wavelet")
  if (is.null(relax_order) || !is.character(relax_order)) {
    stop("'relax_order' must be a character vector.", call. = FALSE)
  }
  relax_order <- as.character(relax_order)

  if (anyNA(relax_order) || any(!nzchar(relax_order))) {
    stop("'relax_order' must not contain NA/empty strings.", call. = FALSE)
  }
  if (any(duplicated(relax_order))) {
    stop("'relax_order' must not contain duplicates.", call. = FALSE)
  }
  if (!all(relax_order %in% allowed) || !setequal(relax_order, allowed)) {
    stop(
      "'relax_order' must contain exactly these filters once each: ",
      paste(allowed, collapse = ", "),
      call. = FALSE
    )
  }

  RELAX_ORDER <- relax_order

  # ---------------------------------------------------------------------------
  # Bounds defaults
  # ---------------------------------------------------------------------------
  b_list <- modifyList(filter_warm_bounds_defaults(), filter_bounds)
  b <- list2env(b_list, parent = environment())
  b$relax_max_iter <- as.integer(b$relax_max_iter)

  # Validate tail parameters
  b$tail_low_p   <- as.numeric(b$tail_low_p)
  b$tail_high_p  <- as.numeric(b$tail_high_p)
  b$tail_tol_log <- as.numeric(b$tail_tol_log)
  b$tail_eps     <- as.numeric(b$tail_eps)

  if (!is.finite(b$tail_low_p) || b$tail_low_p <= 0 || b$tail_low_p >= 0.5) {
    stop("filter_bounds$tail_low_p must be in (0, 0.5).", call. = FALSE)
  }
  if (!is.finite(b$tail_high_p) || b$tail_high_p <= 0.5 || b$tail_high_p >= 1) {
    stop("filter_bounds$tail_high_p must be in (0.5, 1).", call. = FALSE)
  }
  if (!is.finite(b$tail_tol_log) || b$tail_tol_log <= 0) {
    stop("filter_bounds$tail_tol_log must be a positive finite number.", call. = FALSE)
  }
  if (!is.finite(b$tail_eps) || b$tail_eps <= 0) {
    stop("filter_bounds$tail_eps must be a positive finite number.", call. = FALSE)
  }

  # ---------------------------------------------------------------------------
  # RNG management
  # ---------------------------------------------------------------------------
  if (!is.null(seed)) {
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      get(".Random.seed", envir = .GlobalEnv)
    } else {
      NULL
    }
    on.exit({ if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = .GlobalEnv) }, add = TRUE)
    .set_seed_fixed_kind(seed)
  }

  # Both series are used whole; see the "One observed record" section above.
  obs_use <- obs_series
  sim_use <- if (is.matrix(sim_series)) sim_series else as.matrix(sim_series)

  # ---------------------------------------------------------------------------
  # Base statistics
  # ---------------------------------------------------------------------------
  obs_mean <- mean(obs_use)
  obs_sd   <- stats::sd(obs_use)

  sim_means <- colMeans(sim_use)
  sim_sds   <- sqrt(colSums((sim_use - rep(sim_means, each = nrow(sim_use)))^2) / (nrow(sim_use) - 1))

  eps0 <- 1e-10
  rel_diff_vec <- function(sim, obs) {
    if (!is.finite(obs) || abs(obs) < eps0) rep(0, length(sim)) else (sim - obs) / obs
  }
  mean_rel_diff <- rel_diff_vec(sim_means, obs_mean)
  sd_rel_diff   <- rel_diff_vec(sim_sds,   obs_sd)

  # ---------------------------------------------------------------------------
  # Tail metrics
  # ---------------------------------------------------------------------------
  tail_stats <- compute_tailmass_metrics(
    obs_use = obs_use,
    sim_series_stats = sim_use,
    tail_low_p = b$tail_low_p,
    tail_high_p = b$tail_high_p,
    tail_eps = b$tail_eps
  )

  .recompute_tailmass <- function() {
    tail_stats <<- compute_tailmass_metrics(
      obs_use = obs_use,
      sim_series_stats = sim_use,
      tail_low_p = b$tail_low_p,
      tail_high_p = b$tail_high_p,
      tail_eps = b$tail_eps
    )
  }

  # ---------------------------------------------------------------------------
  # Spectral matching metrics
  # ---------------------------------------------------------------------------

  spectral_results <- compute_spectral_metrics(
    obs_use = obs_use,
    sim_series_stats = sim_use,
    wavelet_pars = wavelet_args,
    modwt_n_levels = modwt_n_levels,
    n_sig_peaks_max = b$n_sig_peaks_max,
    peak_period_tol = b$peak_period_tol,
    peak_mag_tol_log = b$peak_mag_tol_log,
    eps = b$spectral_eps,
    cache_gws = cache_gws
  )

  wavelet_active <- spectral_results$active
  spectral_metrics <- spectral_results$metrics
  spectral_diag <- spectral_results$diagnostics

  period <- spectral_results$period
  gws_obs <- spectral_results$gws_obs
  gws_signif <- spectral_results$gws_signif
  gws_signif_display <- spectral_results$gws_signif_display

  if (isTRUE(wavelet_active) && !is.null(spectral_diag$period_max)) {
    if (isTRUE(spectral_diag$n_sig_peaks_beyond > 0L)) {
      .log(sprintf("Significant periods not tested: %d, beyond the comparable %.1f years",
                   spectral_diag$n_sig_peaks_beyond, spectral_diag$period_max),
           tag = "FILTER", verbose = verbose)
    }
  }

  # ---------------------------------------------------------------------------
  # Helpers
  # ---------------------------------------------------------------------------
  .pool_from_pass <- function(pass_list) {
    ok <- rep(TRUE, n_rlz)
    for (nm in names(pass_list)) {
      v <- pass_list[[nm]]
      if (!is.null(v)) ok <- ok & as.logical(v)
    }
    which(ok)
  }

  # Relaxing the wavelet criterion can end with switching it off, which has to
  # happen here and not in the frame of the helper.
  filter_env <- environment()
  .relax_one <- function(filter_name) {
    relax_bounds_one_filter(
      filter_name = filter_name,
      bounds_env = b,
      wavelet_active_env = filter_env,
      recompute_tailmass_fn = .recompute_tailmass
    )
  }

  .pass_vectors_current <- function() {
    pass_mean <- abs(mean_rel_diff) <= b$mean
    pass_sd   <- abs(sd_rel_diff)   <= b$sd

    pass_tail_low  <- is.finite(tail_stats$logdiff_low)  & (tail_stats$logdiff_low  <= b$tail_tol_log)
    pass_tail_high <- is.finite(tail_stats$logdiff_high) & (tail_stats$logdiff_high <= b$tail_tol_log)

    pass_wavelet <- rep(TRUE, n_rlz)
    if (isTRUE(wavelet_active)) {

      pass_cor <- is.finite(spectral_metrics$spectral_cor) &
        (spectral_metrics$spectral_cor >= b$spectral_cor_min)

      pass_peak <- rep(TRUE, n_rlz)
      n_sig <- 0L
      if (!is.null(spectral_diag$n_sig_peaks_found)) n_sig <- as.integer(spectral_diag$n_sig_peaks_found)

      if (n_sig > 0L) {
        pass_peak <- is.finite(spectral_metrics$peak_match_frac) &
          (spectral_metrics$peak_match_frac >= b$peak_match_frac_min)
      }

      pass_wavelet <- pass_cor & pass_peak
    }

    list(
      mean      = pass_mean,
      sd        = pass_sd,
      tail_low  = pass_tail_low,
      tail_high = pass_tail_high,
      wavelet   = pass_wavelet
    )
  }

  passes <- .pass_vectors_current()
  pool_idx <- .pool_from_pass(passes)

  # ---------------------------------------------------------------------------
  # Relaxation loop
  # ---------------------------------------------------------------------------
  relax_log <- character(0)
  selection_mode <- "tiered"

  iter <- 0L
  while (length(pool_idx) < n_select && iter < b$relax_max_iter) {
    iter <- iter + 1L

    active <- names(passes)[!vapply(passes, is.null, logical(1))]
    active <- intersect(RELAX_ORDER, active)
    if (length(active) == 0) break

    rates <- vapply(active, function(nm) mean(passes[[nm]]), numeric(1))
    filter_to_relax <- active[which.min(rates)]

    before_pool <- length(pool_idx)

    rel <- .relax_one(filter_to_relax)
    if (!isTRUE(rel$changed)) break

    passes <- .pass_vectors_current()
    pool_idx <- .pool_from_pass(passes)

    note <- sprintf(
      "Relaxed '%s': %s | pool %s -> %s",
      filter_to_relax,
      rel$msg,
      format(before_pool, big.mark = ","),
      format(length(pool_idx), big.mark = ",")
    )
    relax_log <- c(relax_log, sprintf("Iteration %d: %s", iter, note))
  }

  # ---------------------------------------------------------------------------
  # Fallback if needed
  # ---------------------------------------------------------------------------
  if (length(pool_idx) < n_select) {
    selection_mode <- "closest_mean_fallback"
    pool_idx <- order(abs(mean_rel_diff))[seq_len(n_select)]
  }

  # ---------------------------------------------------------------------------
  # Select from pool
  # ---------------------------------------------------------------------------
  # Prefer best peak matching first, then overall spectral shape.
  # If no significant peaks exist, fall back to spectral correlation only.
  idx_pool <- pool_idx

  peak_score <- spectral_metrics$peak_match_frac[idx_pool]
  cor_score  <- spectral_metrics$spectral_cor[idx_pool]

  has_sig_peaks <- !is.null(spectral_diag$n_sig_peaks_found) &&
    is.finite(spectral_diag$n_sig_peaks_found) &&
    as.integer(spectral_diag$n_sig_peaks_found) > 0L

  if (has_sig_peaks) {

    # Order: highest peak_match_frac, then highest spectral_cor
    ord <- order(
      -ifelse(is.finite(peak_score), peak_score, -Inf),
      -ifelse(is.finite(cor_score),  cor_score,  -Inf)
    )

  } else {

    # No significant peaks to enforce: rank by overall spectral shape only
    ord <- order(-ifelse(is.finite(cor_score), cor_score, -Inf))
  }

  idx_select <- idx_pool[ord][seq_len(n_select)]
  selection_mode <- if (selection_mode == "tiered") "ranked_wavelet_priority" else selection_mode


  # ---------------------------------------------------------------------------
  # Summary table
  # ---------------------------------------------------------------------------
  report_filters <- c("mean", "sd", "tail_low", "tail_high", "wavelet")
  n_passed <- vapply(report_filters, function(nm) {
    if (!is.null(passes[[nm]])) sum(passes[[nm]]) else NA_integer_
  }, integer(1))
  pct_passed <- vapply(report_filters, function(nm) {
    if (!is.null(passes[[nm]])) mean(passes[[nm]]) * 100 else NA_real_
  }, numeric(1))

  summary <- data.frame(
    filter = report_filters,
    n_passed = n_passed,
    pct_passed = pct_passed,
    selection_mode = selection_mode,
    stringsAsFactors = FALSE
  )

  if (verbose) {
    .log_filter_summary(
      passes = passes, n_selected = length(idx_select), start = b_list, end = as.list(b),
      n_relaxed = length(relax_log), fallback = selection_mode == "closest_mean_fallback",
      no_peak = isTRUE(spectral_diag$n_sig_peaks_found == 0L),
      wavelet_off = !isTRUE(wavelet_active)
    )
  }

  # ---------------------------------------------------------------------------
  # Plots
  # ---------------------------------------------------------------------------
  plots_out <- NULL
  if (make_plots) {

    if (length(pool_idx) < 1L) {
      warning("make_plots=TRUE but final pool is empty; plots=NULL.", call. = FALSE)
    } else {

      plots_out <- plot_filter_diagnostics(
        obs_series    = obs_use,
        sim_series    = sim_use,
        pool          = idx_select,
        rel_diff_mean = mean_rel_diff,
        rel_diff_sd   = sd_rel_diff,
        tail_metrics  = tail_stats,
        power_period  = period,
        power_obs     = gws_obs,
        # Display curve, not the inference one: see compute_spectral_metrics().
        power_signif  = if (is.null(gws_signif_display)) gws_signif else gws_signif_display,
        wavelet_pars  = wavelet_args,
        wavelet_q     = b$plot_wavelet_q,
        plot_style    = plot_style
      )
    }
  }

  # ---------------------------------------------------------------------------
  # Return
  # ---------------------------------------------------------------------------
  diagnostics <- list(
    n_obs = n_obs0,
    n_sim = n_sim0,
    n_periods = length(period),
    pool_idx = pool_idx,
    selected_idx = idx_select,
    relax_log = relax_log,
    spectral_diag = spectral_diag,
    spectral_metrics = spectral_metrics,
    final_bounds = as.list(b)
  )

  if (cache_gws) {
    diagnostics$gws_cache <- spectral_results$gws_cache
  }

  list(
    pool = sim_series[, pool_idx, drop = FALSE],
    selected = sim_series[, idx_select, drop = FALSE],
    summary = summary,
    diagnostics = diagnostics,
    plots = plots_out
  )
}


#' WARM filtering default bounds
#'
#' @description
#' Returns internal default bounds for \code{filter_warm_pool()}.
#'
#' The defaults are designed to be moderately selective for annual records on the
#' order of 50 to 100 years. Typical usage is to override only a small subset of
#' entries via \code{filter_bounds = list(...)} while keeping the remaining
#' defaults unchanged.
#'
#' @details
#' The returned list contains thresholds and controls used by the filtering and
#' relaxation logic.
#'
#' Distributional tolerances:
#' \describe{
#'   \item{mean}{Maximum absolute relative difference in the mean between a
#'   simulated realization and the observed series. Default 0.03.}
#'   \item{sd}{Maximum absolute relative difference in standard deviation between
#'   a simulated realization and the observed series. Default 0.03.}
#' }
#'
#' Tail mass behavior:
#' \describe{
#'   \item{tail_low_p}{Lower quantile used to define the low tail threshold in the
#'   observed series. Default 0.20.}
#'   \item{tail_high_p}{Upper quantile used to define the high tail threshold in
#'   the observed series. Default 0.80.}
#'   \item{tail_tol_log}{Maximum absolute log difference between simulated and
#'   observed tail mass metrics. Default log(1.25), i.e. the simulated tail mass
#'   must be within a factor of 1.25 of the observed. Looser than the 3 percent
#'   allowed on \code{mean} and \code{sd} because tail mass, computed over the
#'   few points beyond a quantile of a two-decade record, is a far noisier
#'   statistic; at log(1.03) this criterion admitted well under one percent of
#'   candidates and the relaxation loop ended up setting the effective bound.}
#'   \item{tail_eps}{Positive constant used for numerical stability in log
#'   transforms. Default 1e-5.}
#' }
#'
#' Spectral similarity:
#' \describe{
#'   \item{spectral_cor_min}{Minimum correlation between log transformed observed
#'   and simulated global wavelet spectra. Default 0.60.}
#'   \item{spectral_eps}{Positive constant used for numerical stability in
#'   spectral log transforms. Default 1e-10.}
#' }
#'
#' Peak matching. This criterion is deliberately length-adaptive: it constrains
#' candidates only at periods the observed record can actually support a
#' significance test at. The cone of influence leaves roughly the shortest third
#' of the period range testable, so on a 20-year annual series nothing beyond
#' about 3.5 years qualifies, no observed peak is found, and every candidate
#' passes. On a longer record peaks become testable and the criterion starts to
#' bite by itself.
#'
#' Matching the strongest peaks regardless of significance was considered and
#' rejected. It is not redundant -- measured against the spectral correlation it
#' discriminates on something largely independent (r = 0.11) -- but on the
#' packaged 20-year record the two strongest peaks sit at 5.8 and 16.5 years,
#' and requiring simulated traces to reproduce a 16.5-year cycle seen in 20
#' years of data selects for a sampling artefact.
#'
#' \describe{
#'   \item{n_sig_peaks_max}{Maximum number of significant observed spectral peaks
#'   to enforce. Default 2.}
#'   \item{peak_period_tol}{Tolerance for matching peak periods in log2 period
#'   space. Default 0.50.}
#'   \item{peak_mag_tol_log}{Tolerance for matching peak magnitudes as the
#'   absolute log ratio between simulated and observed peak power. Default
#'   log(1.5).}
#'   \item{peak_match_frac_min}{Minimum fraction of significant observed peaks
#'   that must be matched. Default 1.0 -- every peak that was found, which on a
#'   short record is none, in which case the criterion admits everything. A
#'   default of 1.0 therefore reads as strict but is only as strict as the
#'   record allows; check \code{diagnostics$spectral_diag$n_sig_peaks_found}
#'   before concluding this filter did anything.}
#' }
#'
#' Plot controls:
#' \describe{
#'   \item{plot_wavelet_q}{Two probabilities used to summarize simulated spectra
#'   in diagnostic plots. Default c(0, 1), their full range.}
#' }
#'
#' Relaxation controls:
#' \describe{
#'   \item{relax_mult}{Multiplicative factor applied when relaxing some bounds.
#'   Default 1.25.}
#'   \item{relax_mean_max}{Maximum allowed mean tolerance during relaxation.
#'   Default 0.25.}
#'   \item{relax_sd_max}{Maximum allowed sd tolerance during relaxation.
#'   Default 0.25.}
#'   \item{relax_tail_tol_log_max}{Maximum tail tolerance during relaxation.
#'   Default log(2.0).}
#'   \item{relax_tail_p_step}{Step size for relaxing tail quantiles. Default
#'   0.02.}
#'   \item{relax_tail_p_low_max}{Maximum lower tail quantile during relaxation.
#'   Default 0.40.}
#'   \item{relax_tail_p_high_min}{Minimum upper tail quantile during relaxation.
#'   Default 0.40.}
#'   \item{relax_spectral_cor_step}{Decrement applied to spectral_cor_min during
#'   wavelet relaxation. Default 0.05.}
#'   \item{relax_spectral_cor_min}{Minimum spectral_cor_min allowed during
#'   relaxation. Default 0.30.}
#'   \item{relax_peak_match_frac_step}{Decrement applied to peak_match_frac_min
#'   during wavelet relaxation. Default 0.10.}
#'   \item{relax_peak_match_frac_min}{Minimum peak_match_frac_min allowed during
#'   relaxation. Default 0.00.}
#'   \item{relax_max_iter}{Maximum number of relaxation iterations. Default 20.}
#' }
#'
#' @return Named list of default bounds using snake case keys.
#' @seealso [filter_warm_pool()]
#' @examples
#' str(filter_warm_bounds_defaults())
#' @export
filter_warm_bounds_defaults <- function() {
  list(
    # --- distributional tolerances (relative diff) ---
    mean = 0.03,
    sd   = 0.03,

    # --- tail behaviour ---
    tail_low_p   = 0.20,
    tail_high_p  = 0.80,
    # log(1.25), not log(1.03). The mean and sd bounds are 3 percent because a
    # mean and a standard deviation are stable statistics; tail mass over the
    # four-or-so points beyond a quantile of a 21-year record is not, and its
    # natural spread across candidates drawn from the fitted model is tens of
    # percent. At log(1.03) it admitted 0.4 percent of candidates, so it was
    # always the lowest pass rate, always the criterion the relaxation loop
    # picked, and the loop -- which stops the moment the pool reaches n_select
    # -- ended up doing the calibration. At generate_weather()'s own defaults
    # that left a pool of 24 out of 5000 for 20 realizations, so the tiered
    # ranking had almost nothing to choose between and the documented
    # filter-then-select design was in practice relax-until-just-enough.
    #
    # log(1.25) still rejects roughly 97 percent of candidates, so it remains a
    # real constraint; it leaves a pool of about 157 and needs no relaxation.
    # It also sits well inside relax_tail_tol_log_max = log(2.0), which the
    # relaxation ceiling already treats as acceptable.
    tail_tol_log = log(1.25),
    tail_eps     = 1e-5,

    # --- spectral matching (overall shape) ---
    spectral_cor_min = 0.60,
    spectral_eps     = 1e-10,

    # --- peak matching (significant observed peaks only) ---
    n_sig_peaks_max      = 2L,
    peak_period_tol      = 0.50,     # tolerance in log2(period) (octaves)
    peak_mag_tol_log     = log(1.5), # abs(log(sim/obs)) <= log(1.5) => within 50%
    peak_match_frac_min  = 1.0,      # require all significant peaks found to match (set <1 to relax)

    # --- plotting diagnostics ---
    plot_wavelet_q = c(0, 1),

    # --- relaxation controls ---
    relax_mult     = 1.25,
    relax_mean_max = 0.25,
    relax_sd_max   = 0.25,

    relax_tail_tol_log_max = log(2.0),
    relax_tail_p_step      = 0.02,
    relax_tail_p_low_max   = 0.40,
    relax_tail_p_high_min  = 0.40,

    # Spectral relaxation
    relax_spectral_cor_step     = 0.05,
    relax_spectral_cor_min      = 0.30,
    relax_peak_match_frac_step  = 0.10,
    relax_peak_match_frac_min   = 0.00,
    relax_max_iter = 20L
  )
}



# ==============================================================================
# Spectral Matching Metrics
# ==============================================================================

#' Find local maxima indices in a numeric vector
#'
#' @description
#' Scans a numeric vector and returns indices of local maxima. A local maximum is
#' defined by comparing each element to its immediate neighbors.
#'
#' Uses vectorized operations for O(n) complexity instead of loop-based O(n^2).
#'
#' @param x Numeric vector. Values to scan for local maxima.
#' @param strict Logical scalar. If TRUE, requires strict inequality on both
#'   sides. If FALSE, allows ties but still requires at least one strict
#'   inequality so flat plateaus do not produce multiple peaks.
#'
#' @return Integer vector of peak indices. Returns an empty integer vector if
#'   fewer than three values are available.
#' @keywords internal
find_local_maxima <- function(x, strict = TRUE) {
  n <- length(x)
  if (n < 3L) return(integer(0))

  # Vectorized comparison: compare middle elements to neighbors
  left  <- x[seq_len(n - 2L)]       # x[1:(n-2)]
  mid   <- x[seq.int(2L, n - 1L)]   # x[2:(n-1)]
  right <- x[seq.int(3L, n)]        # x[3:n]

  if (strict) {
    is_peak <- (mid > left) & (mid > right)
  } else {
    is_peak <- (mid >= left) & (mid >= right) & ((mid > left) | (mid > right))
  }

  which(is_peak) + 1L
}


#' Identify significant peaks in an observed global wavelet spectrum
#'
#' @description
#' Detects local maxima in an observed global wavelet spectrum and keeps only
#' those peaks whose power exceeds the corresponding significance curve value.
#'
#' Peaks are ranked by signal to noise ratio defined as power divided by
#' significance, then by power. Up to \code{n_max} peaks are returned.
#'
#' If the significance curve is missing or is not aligned to \code{gws}, the
#' function returns an empty result, treating the significance information as
#' unavailable.
#'
#' @details
#' Gaps in \code{gws} are interpolated; gaps in \code{gws_signif} are not, and
#' the asymmetry is deliberate. The spectrum is a measured quantity, so
#' interpolating across a gap in it is reasonable. The significance curve is
#' \code{NA} precisely where the cone of influence leaves too few effective
#' degrees of freedom for the test to run, and filling it there would invent a
#' test the record cannot support. A scale whose threshold is \code{NA} yields
#' no significant peak, which is the correct answer rather than a missing one.
#'
#' This matters most on short records. A 20-year annual series can support a
#' test only out to periods of roughly 3.5 years, so pass \code{gws_signif}
#' unfilled -- supplying a filled curve will report peaks at decadal periods
#' from a threshold carried over from 3.5 years.
#'
#' @param gws Numeric vector. Observed global wavelet spectrum values.
#' @param gws_signif Numeric vector or NULL. Significance curve aligned to
#'   \code{gws}. Must have the same length as \code{gws}.
#' @param period Numeric vector. Period values associated with \code{gws}. Must
#'   have the same length as \code{gws}.
#' @param n_max Integer scalar. Maximum number of significant peaks to return.
#'
#' @return Data frame with one row per selected peak and columns:
#'   \code{idx} index in the spectrum,
#'   \code{period} the period at the peak,
#'   \code{power} the peak power,
#'   \code{signif} the significance curve value at the peak,
#'   \code{snr} signal to noise ratio.
#'   Returns a data frame with zero rows if no significant peaks are found.
#' @keywords internal
identify_significant_peaks <- function(gws, gws_signif, period, n_max = 3L) {

  if (length(gws) < 3L || length(period) != length(gws)) {
    return(data.frame(idx = integer(0), period = numeric(0),
                      power = numeric(0), signif = numeric(0), snr = numeric(0)))
  }

  # The power curve is a measured quantity, so interpolating across a gap in it
  # is reasonable. The threshold is not: it is NA exactly where the cone of
  # influence leaves too few effective degrees of freedom to run the test, and
  # filling it there invents a test that the record cannot support. On a
  # 20-year annual series only periods up to about 3.5 years are testable, so a
  # filled threshold was declaring 5.8-year peaks significant off a value
  # carried over from 3.5 years. Hence: fill the power, never the threshold.
  gws_clean <- fill_nearest(as.numeric(gws))

  # If signif is missing or wrong length: treat as "no significance available"
  if (is.null(gws_signif) || !is.numeric(gws_signif) || length(gws_signif) != length(gws_clean)) {
    return(data.frame(idx = integer(0), period = numeric(0),
                      power = numeric(0), signif = numeric(0), snr = numeric(0)))
  }

  signif_clean <- as.numeric(gws_signif)

  peak_idx <- find_local_maxima(gws_clean, strict = FALSE)
  if (length(peak_idx) == 0L) {
    return(data.frame(idx = integer(0), period = numeric(0),
                      power = numeric(0), signif = numeric(0), snr = numeric(0)))
  }

  # Significant peaks only
  keep <- is.finite(gws_clean[peak_idx]) & is.finite(signif_clean[peak_idx]) &
    (gws_clean[peak_idx] > signif_clean[peak_idx])

  peak_idx <- peak_idx[keep]
  if (length(peak_idx) == 0L) {
    return(data.frame(idx = integer(0), period = numeric(0),
                      power = numeric(0), signif = numeric(0), snr = numeric(0)))
  }

  snr <- gws_clean[peak_idx] / pmax(signif_clean[peak_idx], 1e-12)

  # Rank by SNR then by power
  ord <- order(snr, gws_clean[peak_idx], decreasing = TRUE)
  peak_idx <- peak_idx[ord]
  snr <- snr[ord]

  n_keep <- min(as.integer(n_max), length(peak_idx))
  peak_idx <- peak_idx[seq_len(n_keep)]
  snr <- snr[seq_len(n_keep)]

  data.frame(
    idx = peak_idx,
    period = period[peak_idx],
    power = gws_clean[peak_idx],
    signif = signif_clean[peak_idx],
    snr = snr
  )
}


# Compares simulated global wavelet spectra, one per column, with the observed one.
# Returns for each column the correlation of the log spectra, the share of the
# significant observed peaks it matches, and the mean absolute log ratio of the
# matched peaks (NA without a match). A peak is matched when the highest simulated
# power within `period_tol` (in log2 periods) agrees with the observed power
# within `mag_tol_log`. Without observed peaks every column matches.
.spectral_match <- function(gws_obs, gws_sim, period, obs_peaks,
                            period_tol = 0.5, mag_tol_log = log(1.5), eps = 1e-10) {
  gws_sim <- pmax(gws_sim, eps)
  log_obs <- log(pmax(gws_obs, eps))
  log_sim <- log(gws_sim)
  spectral_cor <- if (length(log_obs) < 3L) {
    rep(NA_real_, ncol(gws_sim))
  } else {
    as.vector(stats::cor(log_sim, log_obs))
  }

  n_peaks <- if (is.null(obs_peaks)) 0L else nrow(obs_peaks)
  n_matched <- sum_ratio <- numeric(ncol(gws_sim))
  for (i in seq_len(n_peaks)) {
    near <- which(abs(log2(period) - log2(obs_peaks$period[i])) <= period_tol)
    if (length(near) == 0L || !is.finite(obs_peaks$power[i])) next
    power <- gws_sim[near[1L], ]
    for (k in near[-1L]) power <- pmax(power, gws_sim[k, ])
    log_ratio <- abs(log((power + eps) / (obs_peaks$power[i] + eps)))
    matched <- which(log_ratio <= mag_tol_log)
    n_matched[matched] <- n_matched[matched] + 1
    sum_ratio[matched] <- sum_ratio[matched] + log_ratio[matched]
  }

  list(
    spectral_cor = spectral_cor,
    peak_match_frac = if (n_peaks == 0L) rep(1, ncol(gws_sim)) else n_matched / n_peaks,
    peak_mag_mean_abs_log_ratio = ifelse(n_matched > 0, sum_ratio / n_matched, NA_real_)
  )
}



# Global wavelet spectra of many series, one per column of `sim_matrix`, equal to
# the unmasked spectrum of analyze_wavelet_spectrum(). `period` is the grid to
# return them on; NULL keeps the native grid of the series.
#
# The wavelet transform at one scale is linear in the series, so the power
# averaged over time is |R x|^2 for a small matrix R that depends only on the
# scale and the length of the series. R is computed once per scale and applied to
# all series at the same time.
#
# tests/testthat/test-warm_filtering.R holds the two functions together. Any
# change to dj, s0, k0, the padding, the detrending or the normalization in
# analyze_wavelet_spectrum() has to be repeated here.
.compute_gws_batch <- function(sim_matrix, detrend = FALSE, period = NULL) {

  n1 <- nrow(sim_matrix)

  # The scales and frequencies of analyze_wavelet_spectrum()
  s0 <- 2
  dj <- 0.25
  scale <- s0 * 2^((0:floor((1 / dj) * log2(n1 / s0))) * dj)
  n_pad <- 2^(floor(log2(n1) + 0.4999) + 1)
  k <- c(0:floor(n_pad / 2), -rev(seq_len(floor((n_pad - 1) / 2)))) * 2 * pi / n_pad

  # Remove the linear trend if requested, and the mean
  if (isTRUE(detrend)) {
    tt <- seq_len(n1) - (n1 + 1) / 2
    slopes <- as.vector(crossprod(tt, sim_matrix)) / sum(tt^2)
    sim_matrix <- sim_matrix - tcrossprod(tt, slopes)
  }
  sim_matrix <- sim_matrix - rep(colMeans(sim_matrix), each = n1)

  # The transform of a unit impulse in each year gives the matrix of a scale
  impulses <- stats::mvfft(diag(1, n_pad, n1))
  gws <- matrix(NA_real_, length(scale), ncol(sim_matrix))
  for (a in seq_along(scale)) {
    daughter <- morlet_wavelet(k, scale[a], k0 = 6)
    wave <- stats::mvfft(impulses * daughter, inverse = TRUE)[seq_len(n1), , drop = FALSE] / n_pad
    # Directions with a negligible share of the power (below 1e-20) are left out
    dec <- svd(rbind(Re(wave), Im(wave)), nu = 0)
    keep <- dec$d > 1e-10 * dec$d[1L]
    reduced <- t(dec$v[, keep, drop = FALSE]) * dec$d[keep]
    gws[a, ] <- colSums((reduced %*% sim_matrix)^2) / n1
  }

  # Interpolate onto the target periods if they differ, for example because the
  # observed and simulated series differ in length. The caller keeps the target
  # periods inside the shorter series' cone of influence, so rule = 2 never
  # extrapolates there.
  native <- unname(morlet_parameters(k0 = 6)["fourier_factor"]) * scale
  if (is.null(period) || isTRUE(all.equal(native, as.numeric(period)))) return(gws)
  weights <- vapply(seq_along(native), function(a) {
    stats::approx(native, as.numeric(seq_along(native) == a), xout = period, rule = 2)$y
  }, numeric(length(period)))
  matrix(weights, length(period)) %*% gws
}


#' Compute spectral metrics for an ensemble of realizations
#'
#' @description
#' Computes wavelet based spectral similarity metrics between an observed annual
#' series and each realization in a simulated ensemble.
#'
#' The observed series is analyzed once to obtain a period grid, an observed
#' global wavelet spectrum, a significance curve, and a set of significant peaks.
#' The grid is limited to periods inside the cone of influence of the shorter of
#' the observed and simulated series. Each simulated realization is then
#' analyzed on that grid and is scored using:
#' 1) correlation between log transformed spectra, and
#' 2) significant peak match fraction and magnitude agreement.
#'
#' @param obs_use Numeric vector. Observed annual series.
#' @param sim_series_stats Numeric matrix. Simulated ensemble, rows are years and
#'   columns are realizations. Its length may differ from \code{obs_use}.
#' @param wavelet_pars Named list. Parameters passed to
#'   \code{analyze_wavelet_spectrum()}. Expected entries include \code{signif_level},
#'   \code{noise_type}, \code{period_lower_limit}, and \code{detrend}.
#' @param modwt_n_levels Integer or NULL. Number of MODWT levels used in WARM.
#'   Used only for diagnostics. If NULL, a value is estimated from series length.
#' @param n_sig_peaks_max Integer scalar. Maximum number of significant observed
#'   peaks to enforce when computing peak matching metrics.
#' @param peak_period_tol Numeric scalar. Period matching tolerance in log2
#'   period space.
#' @param peak_mag_tol_log Numeric scalar. Magnitude matching tolerance as an
#'   absolute log ratio.
#' @param eps Numeric scalar. Positive constant used for numerical stability in
#'   log transforms and ratios.
#' @param parallel,n_cores Not used. All series are analyzed at once on one core,
#'   which is faster than starting worker processes.
#' @param cache_gws Logical scalar. If TRUE, store simulated global wavelet
#'   spectra in \code{gws_cache}. When FALSE, \code{gws_cache} is returned as
#'   NULL and simulated spectra are not retained.
#'
#' @return Named list with:
#' \describe{
#'   \item{active}{Logical scalar. TRUE when wavelet metrics were computed.}
#'   \item{period}{Numeric vector. Period grid used for all spectra.}
#'   \item{gws_obs}{Numeric vector. Observed global wavelet spectrum on \code{period}.}
#'   \item{gws_signif}{Numeric vector or NULL. COI-masked significance curve on
#'   \code{period}, used for inference. NA at scales the cone of influence cannot
#'   test.}
#'   \item{gws_signif_display}{Numeric vector or NULL. Unmasked significance curve
#'   on \code{period}, finite at every scale. For plotting only -- never for
#'   inference; see \code{\link{plot_filter_diagnostics}}.}
#'   \item{gws_cache}{Numeric matrix or NULL. Simulated spectra on \code{period}
#'   for each realization when \code{cache_gws = TRUE}; otherwise NULL.}
#'   \item{metrics}{List with numeric vectors \code{spectral_cor},
#'   \code{peak_match_frac}, and \code{peak_mag_mean_abs_log_ratio}.}
#'   \item{diagnostics}{List. Summary information including significant peaks
#'   and observed spectrum summary statistics.}
#' }
#'
#' @keywords internal
#' @export
compute_spectral_metrics <- function(obs_use, sim_series_stats, wavelet_pars,
                                     modwt_n_levels = NULL,
                                     n_sig_peaks_max = 2L,
                                     peak_period_tol = 0.50,
                                     peak_mag_tol_log = log(1.5),
                                     eps = 1e-10,
                                     parallel = FALSE,
                                     n_cores = NULL,
                                     cache_gws = FALSE) {

  # WARM decomposes the observed record, so its length sets the levels.
  n_use <- length(obs_use)
  if (is.null(modwt_n_levels) || !is.finite(modwt_n_levels) || modwt_n_levels < 1) {
    modwt_n_levels <- max(2L, floor(log2(n_use)) - 1L)
  }
  modwt_n_levels <- as.integer(modwt_n_levels)

  # -------------------------------------------------------------------------
  # Observed wavelet analysis (sequential; only once)
  # -------------------------------------------------------------------------
  wv_obs <- analyze_wavelet_spectrum(
    obs_use,
    signif = wavelet_pars$signif_level,
    noise  = wavelet_pars$noise_type,
    min_period = wavelet_pars$period_lower_limit,
    detrend = isTRUE(wavelet_pars$detrend),
    mode = "fast"
  )

  if (is.null(wv_obs$period) || !is.numeric(wv_obs$period)) {
    stop("analyze_wavelet_spectrum(obs) must return numeric $period.", call. = FALSE)
  }

  period <- as.numeric(wv_obs$period)

  # Observed GWS (use unmasked when available)
  gws_obs <- if (!is.null(wv_obs$gws_unmasked) && is.numeric(wv_obs$gws_unmasked)) {
    as.numeric(wv_obs$gws_unmasked)
  } else {
    as.numeric(wv_obs$gws)
  }
  gws_obs <- gws_regrid(wv_obs, period, use_unmasked = TRUE)
  gws_obs <- fill_nearest(gws_obs)

  # Significance threshold aligned to 'period'.
  #
  # This is the COI-masked inference curve, not gws_signif_unmasked. The two are
  # not interchangeable: the unmasked curve floors the effective sample size at
  # 1 so a plot has no gaps, which makes it systematically permissive at exactly
  # the long periods this filter cares about. The masked curve is NA where the
  # cone of influence leaves too few degrees of freedom to test at all, and that
  # NA is the answer -- it must survive to identify_significant_peaks().
  #
  # Hence rule = 1 rather than gws_regrid()'s rule = 2: flat extrapolation would
  # carry the last testable threshold out over every untestable scale, which is
  # the same fabrication as filling it.
  gws_signif <- wv_obs$gws_signif

  if (!is.null(gws_signif) && is.numeric(gws_signif)) {
    obs_period <- as.numeric(wv_obs$period)
    keep <- is.finite(obs_period) & is.finite(gws_signif)

    gws_signif <- if (sum(keep) >= 2L) {
      stats::approx(x = obs_period[keep], y = as.numeric(gws_signif)[keep],
                    xout = period, rule = 1)$y
    } else {
      rep(NA_real_, length(period))
    }
  } else {
    gws_signif <- NULL
  }

  # Display-only companion to the curve above. Plots need a threshold that is
  # finite at every scale, or the line breaks off wherever the COI stops
  # supporting a test -- which is what made warm_annual_wavelet.png draw a red
  # stub over the first few periods while obs_power_spectra.png, which already
  # used the unmasked curve, drew it across the whole axis. Kept as a separate
  # element rather than filled into gws_signif: this one must never reach
  # identify_significant_peaks() or n_testable_scales.
  gws_signif_display <- wv_obs$gws_signif_unmasked

  if (is.null(gws_signif_display) || !is.numeric(gws_signif_display) ||
      length(gws_signif_display) != length(period)) {
    gws_signif_display <- gws_signif
  } else {
    gws_signif_display <- as.numeric(gws_signif_display)
  }

  # Common period range. The observed record and the candidates may differ in
  # length, and a spectrum is only comparable where both series resolve the
  # period: inside the cone of influence of the shorter one, whose widest point
  # is at mid-series. Beyond it the shorter series' spectrum is edge effects, or
  # (for the candidates) an extrapolation of their native period grid.
  n_short <- min(length(obs_use), nrow(sim_series_stats))
  period_max <- unname(morlet_parameters(k0 = 6)["coi"]) * floor((n_short - 1L) / 2L)
  all_peaks <- identify_significant_peaks(
    gws = gws_obs, gws_signif = gws_signif, period = period,
    n_max = length(period)
  )
  n_sig_peaks_beyond <- sum(all_peaks$period > period_max)
  common <- period <= period_max
  if (sum(common) < 2L) {
    stop("The shorter series is too short for spectral matching: no two ",
         "periods fall inside its cone of influence.", call. = FALSE)
  }
  period <- period[common]
  gws_obs <- gws_obs[common]
  if (!is.null(gws_signif)) gws_signif <- gws_signif[common]
  if (!is.null(gws_signif_display)) gws_signif_display <- gws_signif_display[common]

  # Significant observed peaks only. Peak power comes from the unmasked curve so
  # it is comparable with the simulated spectra, which are unmasked by
  # construction; only the threshold above is an inference quantity.
  obs_peaks_sig <- identify_significant_peaks(
    gws = gws_obs,
    gws_signif = gws_signif,
    period = period,
    n_max = n_sig_peaks_max
  )

  # How many scales the record can actually support a test at. Reported rather
  # than logged here: this function takes no `verbose`, and filter_warm_pool()
  # does. .spectral_match() returns peak_match_frac = 1 for an empty
  # peak set, so every candidate passes and the filter shows a 100 percent pass
  # rate -- which reads as a criterion being met rather than one that never ran,
  # and is worth saying out loud where the caller controls the output.
  n_testable_scales <- sum(is.finite(gws_signif))

  gws_sim <- .compute_gws_batch(sim_series_stats, detrend = isTRUE(wavelet_pars$detrend),
                                period = period)
  metrics <- .spectral_match(
    gws_obs = gws_obs, gws_sim = gws_sim, period = period, obs_peaks = obs_peaks_sig,
    period_tol = peak_period_tol, mag_tol_log = peak_mag_tol_log, eps = eps
  )

  spectral_diag <- list(
    modwt_n_levels = modwt_n_levels,
    n_periods = length(period),
    period_max = period_max,
    obs_peaks_sig = obs_peaks_sig,
    n_sig_peaks_found = nrow(obs_peaks_sig),
    n_sig_peaks_beyond = n_sig_peaks_beyond,
    n_testable_scales = n_testable_scales,
    gws_obs_summary = c(
      min = min(gws_obs, na.rm = TRUE),
      median = stats::median(gws_obs, na.rm = TRUE),
      max = max(gws_obs, na.rm = TRUE)
    )
  )

  list(
    active = TRUE,
    period = period,
    gws_obs = gws_obs,
    gws_signif = gws_signif,
    gws_signif_display = gws_signif_display,
    gws_cache = if (isTRUE(cache_gws)) gws_sim,
    metrics = metrics,
    diagnostics = spectral_diag
  )
}



# ==============================================================================
# Tail-mass Metrics
# ==============================================================================

#' Compute tail mass metrics for filtering
#'
#' @description
#' Computes tail mass metrics for an observed series and a simulated ensemble.
#' Tail mass metrics quantify how much probability mass lies beyond observed
#' quantile thresholds, expressed as normalized deficit or excess mass.
#'
#' The method uses robust scale estimation for normalization. The scale is chosen
#' as IQR when available, otherwise MAD, otherwise standard deviation, otherwise 1.
#' Tail masses are normalized by series length and scale to make values more
#' comparable across datasets.
#'
#' The returned log difference vectors are used by \code{filter_warm_pool()} to
#' decide whether a realization passes tail filters.
#'
#' @param obs_use Numeric vector. Observed annual values after any window
#'   alignment performed by the caller.
#' @param sim_series_stats Numeric matrix. Simulated values aligned to
#'   \code{obs_use}. Rows are years and columns are realizations.
#' @param tail_low_p Numeric scalar. Lower tail quantile probability used to
#'   compute the low threshold on the observed series.
#' @param tail_high_p Numeric scalar. Upper tail quantile probability used to
#'   compute the high threshold on the observed series.
#' @param tail_eps Numeric scalar. Positive constant added inside log transforms
#'   to avoid log of zero.
#'
#' @return Named list with tail thresholds, scale, observed and simulated tail
#'   mass metrics, and log difference vectors:
#' \describe{
#'   \item{thr_low}{Lower threshold from the observed series.}
#'   \item{thr_high}{Upper threshold from the observed series.}
#'   \item{scale_obs}{Robust scale used for normalization.}
#'   \item{M_obs_low}{Observed low tail deficit mass.}
#'   \item{M_obs_high}{Observed high tail excess mass.}
#'   \item{M_sim_low}{Vector of simulated low tail deficit masses.}
#'   \item{M_sim_high}{Vector of simulated high tail excess masses.}
#'   \item{logdiff_low}{Vector of absolute log differences for low tail mass.}
#'   \item{logdiff_high}{Vector of absolute log differences for high tail mass.}
#' }
#'
#' @keywords internal
#' @export
compute_tailmass_metrics <- function(obs_use, sim_series_stats,
                                     tail_low_p, tail_high_p, tail_eps) {

  n_use <- length(obs_use)
  n_realizations <- ncol(sim_series_stats)

  # Robust scale with fallback hierarchy: IQR -> MAD -> SD -> 1
  scale_obs <- stats::IQR(obs_use, na.rm = TRUE, type = 7)
  if (!is.finite(scale_obs) || scale_obs <= 0) {
    scale_obs <- stats::mad(obs_use, constant = 1, na.rm = TRUE)
  }
  if (!is.finite(scale_obs) || scale_obs <= 0) {
    scale_obs <- stats::sd(obs_use, na.rm = TRUE)
  }
  if (!is.finite(scale_obs) || scale_obs <= 0) scale_obs <- 1.0

  thr_low <- stats::quantile(obs_use, probs = tail_low_p, names = FALSE, type = 7, na.rm = TRUE)
  thr_high <- stats::quantile(obs_use, probs = tail_high_p, names = FALSE, type = 7, na.rm = TRUE)

  if (!is.finite(thr_low) || !is.finite(thr_high) || !is.finite(scale_obs)) {
    return(list(
      thr_low = NA_real_, thr_high = NA_real_, scale_obs = NA_real_,
      M_obs_low = NA_real_, M_obs_high = NA_real_,
      M_sim_low = rep(NA_real_, n_realizations),
      M_sim_high = rep(NA_real_, n_realizations),
      logdiff_low = rep(Inf, n_realizations),
      logdiff_high = rep(Inf, n_realizations)
    ))
  }

  # Tail mass is a per-observation quantity, so each side is normalised by its
  # own length. Dividing the simulated column sums by the observed length works
  # only while the caller has truncated both to a common length -- which it
  # does today, making this numerically identical -- but it silently encoded
  # that requirement into the metric. Normalising per side makes the function
  # correct for unequal lengths rather than merely unused with them.
  n_sim_rows <- nrow(sim_series_stats)
  denom_obs <- max(n_use * scale_obs, 1e-12)
  denom_sim <- max(n_sim_rows * scale_obs, 1e-12)

  # Lower-tail deficit mass
  X_low <- thr_low - sim_series_stats
  S_sim_low <- colSums(pmax(X_low, 0), na.rm = TRUE)
  S_obs_low <- sum(pmax(thr_low - obs_use, 0), na.rm = TRUE)

  # Upper-tail excess mass
  X_high <- sim_series_stats - thr_high
  S_sim_high <- colSums(pmax(X_high, 0), na.rm = TRUE)
  S_obs_high <- sum(pmax(obs_use - thr_high, 0), na.rm = TRUE)

  M_obs_low <- S_obs_low / denom_obs
  M_obs_high <- S_obs_high / denom_obs
  M_sim_low <- S_sim_low / denom_sim
  M_sim_high <- S_sim_high / denom_sim

  logdiff_low <- abs(log(M_sim_low + tail_eps) - log(M_obs_low + tail_eps))
  logdiff_high <- abs(log(M_sim_high + tail_eps) - log(M_obs_high + tail_eps))

  list(
    thr_low = thr_low,
    thr_high = thr_high,
    scale_obs = scale_obs,
    M_obs_low = M_obs_low,
    M_obs_high = M_obs_high,
    M_sim_low = M_sim_low,
    M_sim_high = M_sim_high,
    logdiff_low = logdiff_low,
    logdiff_high = logdiff_high
  )
}


# ==============================================================================
# Relaxation Logic
# ==============================================================================

#' Relax bounds for one filter family
#'
#' @description
#' Applies one relaxation step for a single filter family and updates the bounds
#' environment in place. This function is called by \code{filter_warm_pool()}.
#'
#' Relaxation behavior by filter family:
#' \describe{
#'   \item{mean}{Increases the mean tolerance up to \code{relax_mean_max}.}
#'   \item{sd}{Increases the sd tolerance up to \code{relax_sd_max}.}
#'   \item{tail_low}{First increases tail tolerance, then increases
#'   \code{tail_low_p} in steps, recomputing tail metrics after changes.}
#'   \item{tail_high}{First increases tail tolerance, then decreases
#'   \code{tail_high_p} in steps, recomputing tail metrics after changes.}
#'   \item{wavelet}{Relaxes spectral correlation threshold, then relaxes peak
#'   match fraction, then disables peak matching, then disables wavelet filtering.}
#' }
#'
#' @param filter_name Character scalar. Filter family to relax. Must be one of
#'   \code{"mean"}, \code{"sd"}, \code{"tail_low"}, \code{"tail_high"},
#'   \code{"wavelet"}.
#' @param bounds_env Environment. Environment containing the current bounds using
#'   snake case keys. Updated in place.
#' @param wavelet_active_env Environment. Environment containing a logical
#'   \code{wavelet_active} flag. May be updated in place.
#' @param recompute_tailmass_fn Function. Callback used to recompute tail mass
#'   metrics when tail quantile thresholds change.
#'
#' @return Named list with:
#'   \code{changed} logical scalar indicating whether a bound was changed,
#'   \code{msg} character message describing the applied change.
#' @keywords internal
#' @noRd
relax_bounds_one_filter <- function(filter_name, bounds_env, wavelet_active_env,
                                    recompute_tailmass_fn) {

  msg <- NULL
  changed <- FALSE
  b <- bounds_env

  if (filter_name == "mean") {
    old <- b$mean
    b$mean <- min(b$mean * b$relax_mult, b$relax_mean_max)
    changed <- (b$mean > old + 1e-15)
    msg <- sprintf("mean tol %.4f -> %.4f", old, b$mean)
  }

  if (filter_name == "sd") {
    old <- b$sd
    b$sd <- min(b$sd * b$relax_mult, b$relax_sd_max)
    changed <- (b$sd > old + 1e-15)
    msg <- sprintf("sd tol %.4f -> %.4f", old, b$sd)
  }

  if (filter_name == "tail_low") {
    if (b$tail_tol_log < b$relax_tail_tol_log_max - 1e-15) {
      old <- b$tail_tol_log
      b$tail_tol_log <- min(b$tail_tol_log * b$relax_mult, b$relax_tail_tol_log_max)
      changed <- TRUE
      msg <- sprintf("tail_tol_log %.4f -> %.4f", old, b$tail_tol_log)
    } else if (b$tail_low_p < b$relax_tail_p_low_max - 1e-15) {
      old <- b$tail_low_p
      b$tail_low_p <- min(b$tail_low_p + b$relax_tail_p_step, b$relax_tail_p_low_max)
      recompute_tailmass_fn()
      changed <- TRUE
      msg <- sprintf("tail_low_p %.2f -> %.2f (recompute)", old, b$tail_low_p)
    } else {
      msg <- "tail_low at limit"
    }
  }

  if (filter_name == "tail_high") {
    if (b$tail_tol_log < b$relax_tail_tol_log_max - 1e-15) {
      old <- b$tail_tol_log
      b$tail_tol_log <- min(b$tail_tol_log * b$relax_mult, b$relax_tail_tol_log_max)
      changed <- TRUE
      msg <- sprintf("tail_tol_log %.4f -> %.4f", old, b$tail_tol_log)
    } else if (b$tail_high_p > b$relax_tail_p_high_min + 1e-15) {
      old <- b$tail_high_p
      b$tail_high_p <- max(b$tail_high_p - b$relax_tail_p_step, b$relax_tail_p_high_min)
      recompute_tailmass_fn()
      changed <- TRUE
      msg <- sprintf("tail_high_p %.2f -> %.2f (recompute)", old, b$tail_high_p)
    } else {
      msg <- "tail_high at limit"
    }
  }

  if (filter_name == "wavelet") {
    wavelet_active <- get("wavelet_active", envir = wavelet_active_env)

    if (!isTRUE(wavelet_active)) {
      msg <- "wavelet already inactive"

    } else if (b$spectral_cor_min > b$relax_spectral_cor_min + 1e-15) {
      # 1) Relax spectral correlation threshold
      old <- b$spectral_cor_min
      b$spectral_cor_min <- max(
        b$spectral_cor_min - b$relax_spectral_cor_step,
        b$relax_spectral_cor_min
      )
      changed <- TRUE
      msg <- sprintf("spectral_cor_min %.2f -> %.2f", old, b$spectral_cor_min)

    } else if (isTRUE(b$peak_match_enabled) &&
               b$peak_match_frac_min > b$relax_peak_match_frac_min + 1e-15) {
      # 2) Relax peak match fraction (only while enabled)
      old <- b$peak_match_frac_min
      b$peak_match_frac_min <- max(
        b$peak_match_frac_min - b$relax_peak_match_frac_step,
        b$relax_peak_match_frac_min
      )
      changed <- TRUE
      msg <- sprintf("peak_match_frac_min %.2f -> %.2f", old, b$peak_match_frac_min)

    } else if (isTRUE(b$peak_match_enabled)) {
      # 3) Disable peak matching
      b$peak_match_enabled <- FALSE
      changed <- TRUE
      msg <- "peak_match_enabled TRUE -> FALSE"

    } else {
      # 4) Disable wavelet filter entirely
      assign("wavelet_active", FALSE, envir = wavelet_active_env)
      changed <- TRUE
      msg <- "wavelet filter disabled"
    }
  }


  list(changed = changed, msg = msg)
}


# ==============================================================================
# Logging Helpers
# ==============================================================================

#' Log the outcome of the filter
#'
#' One line on the bounds that were relaxed, if any, one on the pass rate of each
#' criterion, and one on the selection. The single relaxation steps are in
#' `diagnostics$relax_log` of [filter_warm_pool()].
#' @param passes Named list of logical vectors, one per criterion.
#' @param n_selected Number of series selected.
#' @param start,end Lists of bounds before and after relaxation.
#' @param n_relaxed Number of relaxation steps.
#' @param fallback Whether too few candidates passed.
#' @param no_peak Whether the observed spectrum has no peak to test.
#' @param wavelet_off Whether the wavelet criterion was switched off.
#' @keywords internal
#' @noRd
.log_filter_summary <- function(passes, n_selected, start, end,
                                n_relaxed, fallback, no_peak, wavelet_off = FALSE) {
  if (n_relaxed > 0L) {
    bounds <- c(mean = "mean", sd = "SD", tail_tol_log = "tail tolerance", tail_low_p = "low tail quantile",
                tail_high_p = "high tail quantile", spectral_cor_min = "wavelet correlation",
                peak_match_frac_min = "wavelet peaks matched")
    changed <- names(bounds)[vapply(names(bounds), function(b) !isTRUE(all.equal(start[[b]], end[[b]])), logical(1))]
    steps <- paste0(bounds[changed], " ", vapply(changed, function(b) {
      paste(signif(start[[b]], 2), "to", signif(end[[b]], 2))
    }, ""))
    if (wavelet_off) {
      steps <- c(steps, "wavelet off")
    } else if (isTRUE(start$peak_match_enabled) && !isTRUE(end$peak_match_enabled)) {
      steps <- c(steps, "wavelet peaks off")
    }
    .log(paste0("Criteria relaxed in ", n_relaxed, if (n_relaxed == 1L) " step: " else " steps: ",
                paste(steps, collapse = ", ")), tag = "FILTER")
  }

  if (wavelet_off) passes$wavelet <- NULL
  labels <- c(mean = "mean", sd = "SD", tail_low = "low tail", tail_high = "high tail", wavelet = "wavelet")
  rates <- vapply(passes, function(v) 100 * mean(v), numeric(1))
  .log(paste0(
    "Pass rates: ", paste0(labels[names(rates)], " ", trimws(formatC(rates, format = "fg", digits = 2)), "%", collapse = ", "),
    if (no_peak && !wavelet_off) " (correlation only)"), tag = "FILTER")

  count <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
  all_pass <- Reduce(`&`, passes)
  .log(paste0(
    count(sum(all_pass)), " of ", count(length(all_pass)), " series pass; ", count(n_selected), " selected",
    if (fallback) " by the closest mean, because too few pass"), tag = "FILTER")
  invisible(NULL)
}
