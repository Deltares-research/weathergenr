# =============================================================================
# weathergenr: generate and evaluate synthetic weather, end to end
# =============================================================================
#
# For the selected dataset this script
#   1. reads the daily observations from NetCDF,
#   2. generates synthetic weather realizations,
#   3. evaluates them against the observations.
#
# How to use: edit sections 1 and 2, then source the file.
#   result       generated weather and evaluation, from run_weather_generator()
#   output_dir   folder that holds the saved files
#
# =============================================================================

library(weathergenr)

# =============================================================================
# 1. LOCATION, PERIOD AND AREA
# =============================================================================

# Dataset to run: one of the names below, or the path of your own file.
#
#   Sample climate   Description                        Precipitation (mm/yr)
#   "phoenix"        Hot desert, two rainy seasons                        320
#   "seville"        Mediterranean, dry summers                           480
#   "niamey"         Sahel, one short rainy season                        490
#   "winnipeg"       Cold continental                                     554
#   "nairobi"        Equatorial highland, two rainy seasons               746
#   "pune"           Strong summer monsoon                               1213
#   "bergen"         Wet maritime                                        2112
#   "manaus"         Tropical rainforest                                 2159
#
# Sample climates cover 1981-2025. Two other choices:
#   "ntoum"          ERA5 example basin, 6 grid cells over 2000-2020
#   a file path      your own NetCDF file
dataset <- "ntoum"

# Observed years to use, such as c(1991, 2020), at least 16; NULL = all complete years
obs_period <- NULL

# Number of grid cells, for the sample climates only. The area is a square block:
# 4 (2 x 2), 9, 16, 25, 36, 49, 64, 81, 100, 121, 144, 169, 196 or 225 (15 x 15).
# Cells are about 55 km north-south and at most 70 km east-west. A smaller area
# is the centre of every larger one.
grid_points <- 4

# --- Files and folders ---

# Areas above 4 cells use a 15 x 15 file (about 14 MB) that is not part of the
# package. It is downloaded to this folder the first time a climate is used.
large_dir <- file.path(tools::R_user_dir("weathergenr", "cache"), "climates")
large_url <- "https://github.com/Deltares-research/weathergenr/releases/download/climate-data-1"

# Extra read_netcdf() arguments for your own file, for example to select and
# rename variables:
#   list(var = c("precip", "temp", "tn", "tx"),
#        var_name = c(tn = "temp_min", tx = "temp_max"))
netcdf_args <- list()

# Each run gets its own folder, <output_root>/<dataset>/obs<years>_<date>-<time>;
# sample climates add the area to the dataset name, as in seville_15x15:
#   resampled_dates.csv, sim_dates.csv   observed day behind each simulated day
#   ensemble_check.csv                   observed statistics among the realizations
#   fit_summary.csv                      each realization's difference from the record
#   settings.rds                         data file and settings used; see readRDS()
#   *.png, log_*.txt                     diagnostic figures and console output
output_root <- "C:/TESTS/WEATHERGENR"

# =============================================================================
# 2. GENERATOR SETTINGS
# =============================================================================

# Entries are generate_weather() arguments; see ?generate_weather. Only `vars`
# and `n_realizations` are required: delete or set to NULL any other entry to
# use the package default.
config <- list(
  vars             = c("precip", "temp", "temp_min", "temp_max"),

  obs_period       = obs_period, # Observed years, set in section 1

  # --- Simulation period ---
  year_start_month = 1,          # First month of the (water) year, 1 = January
  start_year       = 2020,       # First simulated year
  n_years          = 50,       # Simulated years; NULL = number of observed years used

  # --- Annual precipitation model (WARM) ---
  warm_var         = "precip",   # Variable that drives the annual model
  warm_signif      = 0.80,       # Significance level for low-frequency signals
  warm_pool_size   = 50000L,     # Candidate annual series drawn before filtering

  # --- Daily resampling ---
  n_realizations   = 11L,        # Synthetic realizations to generate
  wet_q            = 0.20,       # Quantile that separates dry from wet days
  extreme_q        = 0.80,       # Quantile that separates wet from extreme days
  dry_spell_factor = rep(1, 12), # Monthly multiplier on dry-spell length
  wet_spell_factor = rep(1, 12), # Monthly multiplier on wet-spell length

  # --- Run control ---
  seed             = 100L,       # Random seed, for reproducible runs
  parallel         = FALSE,      # Generate realizations in parallel
  n_cores          = NULL,       # Cores for a parallel run; NULL = automatic
  verbose          = TRUE,       # Print progress
  save_plots       = TRUE        # Write diagnostic plots to the output folder
)

# How closely the annual series must match the observations. Uncomment a line
# to change that bound; filter_warm_bounds_defaults() lists every bound and
# its default.
config$warm_filter_bounds <- list(
  # mean             = 0.03,       # Largest relative error in the mean
  # sd               = 0.03,       # Largest relative error in the standard deviation
  # tail_tol_log     = log(1.25),  # Largest log-ratio error in tail mass
  # spectral_cor_min = 0.60        # Smallest correlation between wavelet spectra
)

# Evaluation and logging
eval_max_grids <- 25L            # Grid cells to evaluate; larger areas use a random sample
save_log       <- TRUE           # Save the console output to a log file

# =============================================================================
# 3. RUN
# =============================================================================

# NetCDF file behind the selected dataset
sample_climate <- !file.exists(dataset) && dataset != "ntoum"
if (sample_climate && !grid_points %in% (2:15)^2) {
  stop("`grid_points` must be one of ", paste((2:15)^2, collapse = ", "), ".")
}
n_side <- round(sqrt(grid_points))
sample_dir <- if (grid_points > 4) {
  large_dir
} else {
  system.file("extdata", "climates", package = "weathergenr")
}
nc_file <- if (file.exists(dataset)) {
  dataset
} else if (dataset == "ntoum") {
  system.file("extdata", "ntoum_era5_data.nc", package = "weathergenr")
} else {
  file.path(sample_dir, paste0(dataset, ".nc"))
}
known <- list.files(system.file("extdata", "climates", package = "weathergenr"), "\\.nc$")
if (sample_climate && !basename(nc_file) %in% known) {
  stop("Unknown dataset '", dataset, "'. Use a name from section 1 or a file path.")
}
if (!file.exists(nc_file)) {
  dir.create(large_dir, recursive = TRUE, showWarnings = FALSE)
  options(timeout = max(600, getOption("timeout")))
  partial <- paste0(nc_file, ".part") # An interrupted download is not mistaken for the file
  utils::download.file(paste0(large_url, "/", basename(nc_file)), partial, mode = "wb")
  file.rename(partial, nc_file)
}

observed <- do.call(read_netcdf, c(list(nc_path = nc_file), netcdf_args))
run_name <- tools::file_path_sans_ext(basename(dataset))

# Central block of the sample climate
if (sample_climate) {
  n_file <- max(observed$grid$xind)
  block <- seq_len(n_side) + n_file %/% 2 - n_side %/% 2
  keep <- observed$grid$xind %in% block & observed$grid$yind %in% block
  observed$data <- observed$data[keep]
  observed$grid <- observed$grid[keep, ]
  observed$grid$id <- seq_len(sum(keep))
  run_name <- paste0(run_name, "_", n_side, "x", n_side)
}

# Observed years used, for the name of the run folder
obs_years <- config$obs_period
if (is.null(obs_years)) {
  month <- if (is.null(config$year_start_month)) 1 else config$year_start_month
  dates <- observed$date[format(observed$date, "%m-%d") != "02-29"]
  obs_years <- range(build_historical_dates(dates, month)$complete_wyears)
}

output_dir <- file.path(
  output_root,
  run_name,
  paste0("obs", obs_years[1], "-", obs_years[2], "_", format(Sys.time(), "%Y%m%d-%H%M%S"))
)
dir.create(output_dir, recursive = TRUE)

# Saved before the run, so a failed run also leaves a record of its settings.
saveRDS(
  list(
    nc_file        = normalizePath(nc_file, winslash = "/"),
    netcdf_args    = netcdf_args,
    grid_points    = if (sample_climate) grid_points,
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
