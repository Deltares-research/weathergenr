# =============================================================================
# weathergenr: generate and evaluate synthetic weather, end to end
# =============================================================================
#
# Reads daily observations, generates synthetic weather realizations and
# evaluates them against the observations. Edit sections 1 and 2, then source
# the file. It leaves `result` (generated weather and evaluation) and
# `output_dir` (folder with the saved files).
#
# LOCATION, PERIOD AND AREA
#   dataset      A sample climate, "ntoum", or the path of your own NetCDF file.
#
#                Sample climate  Description                         mm/year
#                "phoenix"       Hot desert, two rainy seasons           320
#                "seville"       Mediterranean, dry summers              480
#                "niamey"        Sahel, one short rainy season           490
#                "winnipeg"      Cold continental                        554
#                "nairobi"       Equatorial highland, two rainy seasons  746
#                "pune"          Strong summer monsoon                  1213
#                "bergen"        Wet maritime                           2112
#                "manaus"        Tropical rainforest                    2159
#
#                They cover 1981-2025 and come from the weathergenr-climates
#                dataset on GitHub. A climate's file (about 14 MB) is downloaded
#                to climate_dir on first use. "ntoum" is the ERA5 example basin,
#                6 cells over 2000-2020.
#   obs_period   Observed years to use, at least 16, such as c(1991, 2020).
#                NULL = all complete years.
#   grid_points  Number of grid cells, for sample climates only: a square block
#                of 4, 9, 16, 25, 36, 49, 64, 81, 100, 121, 144, 169, 196 or
#                225 cells around one centre. A cell is about 55 km north-south
#                and at most 70 km east-west.
#   netcdf_args  Extra read_netcdf() arguments, for example to rename variables:
#                list(var = c("precip", "tn"), var_name = c(tn = "temp_min"))
#
# GENERATOR SETTINGS
#   config holds generate_weather() arguments; see ?generate_weather. Only `vars`
#   and `n_realizations` are required. Delete an entry, or set it to NULL, to use
#   the package default. warm_filter_bounds sets how closely the annual series
#   must match the observations; filter_warm_bounds_defaults() lists all bounds.
#
# OUTPUT
#   Each run gets its own folder, <output_root>/<dataset>/obs<years>_<time>:
#   resampled_dates.csv, sim_dates.csv  observed day behind each simulated day
#   ensemble_check.csv                  observed statistics among the realizations
#   fit_summary.csv                     each realization's difference from the record
#   settings.rds                        data file and settings used; see readRDS()
#   *.png, log_*.txt                    diagnostic figures and console output
#
# =============================================================================

library(weathergenr)

# 1. LOCATION, PERIOD AND AREA ------------------------------------------------

dataset     <- "seville"
obs_period  <- NULL
grid_points <- 4
netcdf_args <- list()

output_root <- "C:/TESTS/WEATHERGENR"
climate_dir <- file.path(tools::R_user_dir("weathergenr", "cache"), "climates")
climate_url <- "https://github.com/Deltares-research/weathergenr/releases/download/weathergenr-climates-v1"

# 2. GENERATOR SETTINGS -------------------------------------------------------

config <- list(
  vars             = c("precip", "temp", "temp_min", "temp_max"),
  obs_period       = obs_period,

  # Simulation period
  year_start_month = 1,          # First month of the (water) year
  start_year       = 2020,       # First simulated year
  n_years          = 50,         # Simulated years; NULL = as many as observed

  # Annual precipitation model (WARM)
  warm_var         = "precip",   # Variable that drives the annual model
  warm_signif      = 0.80,       # Significance level for low-frequency signals
  warm_pool_size   = 50000L,     # Candidate annual series before filtering
  warm_filter_bounds = list(
    # mean             = 0.03,      # Largest relative error in the mean
    # sd               = 0.03,      # Largest relative error in the SD
    # tail_tol_log     = log(1.25), # Largest log-ratio error in tail mass
    # spectral_cor_min = 0.60       # Smallest correlation of wavelet spectra
  ),

  # Daily resampling
  n_realizations   = 11L,        # Synthetic realizations
  wet_q            = 0.20,       # Quantile between dry and wet days
  extreme_q        = 0.80,       # Quantile between wet and extreme days
  dry_spell_factor = rep(1, 12), # Monthly multiplier on dry-spell length
  wet_spell_factor = rep(1, 12), # Monthly multiplier on wet-spell length

  # Run control
  seed             = 100L,       # Random seed
  parallel         = FALSE,      # Generate realizations in parallel
  n_cores          = NULL,       # Cores for a parallel run; NULL = automatic
  verbose          = TRUE,       # Print progress
  save_plots       = TRUE        # Save the diagnostic figures
)

eval_max_grids <- 25L            # Most cells to evaluate; more are sampled
save_log       <- TRUE           # Save the console output

# 3. RUN ----------------------------------------------------------------------

# Finds or downloads the dataset, reads it and cuts out the area
prepare_climate_data <- function(dataset, grid_points, climate_url, climate_dir, netcdf_args = list()) {
  name <- tools::file_path_sans_ext(basename(dataset))
  if (file.exists(dataset) || dataset == "ntoum") {
    nc_file <- if (file.exists(dataset)) {
      dataset
    } else {
      system.file("extdata", "ntoum_era5_data.nc", package = "weathergenr")
    }
    observed <- do.call(read_netcdf, c(list(nc_path = nc_file), netcdf_args))
    return(c(observed, list(nc_file = nc_file, name = name)))
  }

  # Sample climates
  climates <- c(
    "phoenix", "seville", "niamey", "winnipeg", "nairobi", "pune", "bergen", "manaus"
  )
  if (!dataset %in% climates) {
    stop("Unknown dataset '", dataset, "'. Use a name from section 1 or a file path.")
  }
  if (!grid_points %in% (2:15)^2) {
    stop("`grid_points` must be one of ", paste((2:15)^2, collapse = ", "), ".")
  }
  nc_file <- file.path(climate_dir, paste0("weathergenr-climates_", dataset, "_15x15.nc"))
  if (!file.exists(nc_file)) {
    dir.create(climate_dir, recursive = TRUE, showWarnings = FALSE)
    old <- options(timeout = max(600, getOption("timeout")))
    on.exit(options(old))
    partial <- paste0(nc_file, ".part") # An interrupted download is not mistaken for the file
    utils::download.file(paste0(climate_url, "/", basename(nc_file)), partial, mode = "wb")
    file.rename(partial, nc_file)
  }
  observed <- do.call(read_netcdf, c(list(nc_path = nc_file), netcdf_args))

  # Central block of n_side x n_side cells
  n_side <- round(sqrt(grid_points))
  block <- seq_len(n_side) + max(observed$grid$xind) %/% 2 - n_side %/% 2
  keep <- observed$grid$xind %in% block & observed$grid$yind %in% block
  observed$data <- observed$data[keep]
  observed$grid <- observed$grid[keep, ]
  observed$grid$id <- seq_len(sum(keep))
  c(observed, list(nc_file = nc_file, name = paste0(name, "_", n_side, "x", n_side)))
}

observed <- prepare_climate_data(dataset, grid_points, climate_url, climate_dir, netcdf_args)

obs_years <- config$obs_period
if (is.null(obs_years)) {
  month <- if (is.null(config$year_start_month)) 1 else config$year_start_month
  dates <- observed$date[format(observed$date, "%m-%d") != "02-29"]
  obs_years <- range(build_historical_dates(dates, month)$complete_wyears)
}

output_dir <- file.path(
  output_root,
  observed$name,
  paste0("obs", obs_years[1], "-", obs_years[2], "_", format(Sys.time(), "%Y%m%d-%H%M%S"))
)
dir.create(output_dir, recursive = TRUE)

# Saved first, so a failed run also leaves its settings
saveRDS(
  list(
    nc_file        = normalizePath(observed$nc_file, winslash = "/"),
    netcdf_args    = netcdf_args,
    grid_points    = nrow(observed$grid),
    config         = config,
    eval_max_grids = eval_max_grids,
    weathergenr    = as.character(utils::packageVersion("weathergenr"))
  ),
  file.path(output_dir, "settings.rds")
)

result <- run_weather_generator(
  obs_data       = observed$data,
  obs_grid       = observed$grid,
  obs_dates      = observed$date,
  out_dir        = output_dir,
  config         = config,
  eval_max_grids = eval_max_grids,
  log_messages   = save_log
)

for (table in c("ensemble_check", "fit_summary")) {
  utils::write.csv(
    attr(result$evaluation, table),
    file.path(output_dir, paste0(table, ".csv")),
    row.names = FALSE
  )
}

message("Results saved to: ", output_dir)
